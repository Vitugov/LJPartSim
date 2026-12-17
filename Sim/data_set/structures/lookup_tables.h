#pragma once

#include "core/common/device_span.h"
#include "data_set/structures/base_types_declaration.h"
#include "data_set/structures/catalog_tables.h"
#include "data_set/structures/physics_constants_lookup.h"
#include "data_set/structures/tools_lookup.h"


namespace particle_craft::data_set {

    struct LookupTables {
        // The RUNTIME-SIZED catalog (docs/type_palette_plan.md §3.1): global
        // memory, indexed by GLOBAL type ids, no TYPES_LIMIT. Kernels that
        // resolve a type through `Domain` read it; the hot kernels read the
        // window's TypePalette (LJWorkspace::palette) through the
        // palette_shared.cuh stagers instead.
        CatalogTables catalog;
        core::common::DeviceSpan<PhysicsConstantsLookup> physics_constants;
        // Runtime tool parameters (4A step 5, TZ §2.6): channel-written by
        // the ToolsController on events; kernels pick records by launch layer.
        core::common::DeviceSpan<ToolsLookup> tools;
    };
}
