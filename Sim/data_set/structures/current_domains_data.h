#pragma once

#include "data_set/structures/domain_workspace.h"
#include "data_set/structures/domain_workspace_accessor.cuh"
#include "active/domain_neighbors.h"
#include "data_set/structures/domain_accessor.cuh"

namespace particle_craft::data_set
{
    // Structure for passing current domain data between the controller and the data manager
    struct CurrentDomainsData {
        DomainAccessor back_accessor;
        DomainAccessor front_accessor;
        // Per-slot workspace access (D2 sweep): strided views over the igw aux
        // block. base == nullptr means the layer is absent (one-layer back).
        DomainWorkspaceAccessor back_workspace;
        DomainWorkspaceAccessor front_workspace;
        igw::DomainNeighbors* neighbors;
        int domains_count;

        // Default constructor
        CurrentDomainsData()
            : back_accessor{ nullptr }
            , front_accessor{ nullptr }
            , back_workspace{}
            , front_workspace{}
            , neighbors(nullptr)
            , domains_count(0)
        {
        }

        // Constructor with parameters
        CurrentDomainsData(
            DomainAccessor back_accessor,
            DomainAccessor front_accessor,
            DomainWorkspaceAccessor back_workspace,
            DomainWorkspaceAccessor front_workspace,
            igw::DomainNeighbors* neighbors,
            const int domains_count
        ) : back_accessor(back_accessor)
            , front_accessor(front_accessor)
            , back_workspace(back_workspace)
            , front_workspace(front_workspace)
            , neighbors(neighbors)
            , domains_count(domains_count)
        {
        }

        // Check data validity.
        // Back is intentionally NOT required: in one-layer mode the back
        // accessor/workspace are absent; the two-layer drive gates on them.
        bool is_valid() const {
            return front_accessor.domains != nullptr &&
                front_workspace.m_base != nullptr &&
                neighbors != nullptr &&
                domains_count > 0;
        }

        // Layer -> (domain accessor, workspace accessor) selection in ONE place
        // (D3): content edits and any layer-addressed work pick the plane here.
        // 0 = front, 1 = back; any other value falls back to front (callers
        // validate the layer at the API surface before reaching this).
        DomainAccessor layer_accessor(int layer) const {
            return (layer == 1) ? back_accessor : front_accessor;
        }
        DomainWorkspaceAccessor layer_workspace(int layer) const {
            return (layer == 1) ? back_workspace : front_workspace;
        }
        // A layer is present (its plane was allocated) when its accessor is set.
        bool layer_present(int layer) const {
            return (layer == 1)
                ? (back_accessor.domains != nullptr && back_workspace.m_base != nullptr)
                : (front_accessor.domains != nullptr && front_workspace.m_base != nullptr);
        }
    };
}
