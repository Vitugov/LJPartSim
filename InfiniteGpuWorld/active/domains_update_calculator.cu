#include "domains_update_calculator.h"


namespace igw
{
        namespace active
        {
            DomainsUpdateSet DomainsUpdateCalculator::calculateUpdate(
                const GridRect& current_rect, const int world_index)
            {
                const bool world_changed = !first_update && world_index != prev_world_index;
                DomainsUpdateSet result;
                result.add_world_index = world_index;
                result.remove_world_index = world_changed ? prev_world_index : world_index;
                result.current_rect = current_rect;
                result.previous_rect = first_update ? current_rect : prev_rect;

                if (first_update || world_changed) {
                    // First call or world change: full replacement
                    if (!first_update) {
                        prev_rect.addPositionsToVector(result.domains_to_remove);
                    }
                    current_rect.addPositionsToVector(result.domains_to_add);

                    result.has_changes = true;
                }
                else if (current_rect == prev_rect) {
                    // Camera has not moved — no changes
                    return result;
                }
                else {
                    current_rect.computeDifference(prev_rect, result.domains_to_add);
                    prev_rect.computeDifference(current_rect, result.domains_to_remove);

                    result.has_changes = true;
                }

                prev_rect = current_rect;
                prev_world_index = world_index;
                first_update = false;

                return result;
            }
        }
}
