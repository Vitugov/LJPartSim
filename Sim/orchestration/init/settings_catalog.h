#pragma once

// Reads/writes settings.json — the scenario parameters owned by Sim.dll:
// gravity, visual settings, and the world-generation strategy + its params.
//
// Mirrors SubstanceCatalog. The header is nvcc-safe (no nlohmann); all JSON work
// lives in settings_catalog.cpp. On load the catalog owns the world-generation
// JSON text (the "worldGeneration" subtree, verbatim) and hands out a
// SimSettings whose generationSettings.json points into that owned string — so
// the catalog must outlive any Initialize that consumes it (file-static, like
// g_catalog).

#include "shared_structures.h"
#include <string>

namespace particle_craft::settings
{
    using SimSettings = core::shared::SimSettings;

    class SettingsCatalog
    {
    public:
        SettingsCatalog() = default;

        SettingsCatalog(const SettingsCatalog&) = delete;
        SettingsCatalog& operator=(const SettingsCatalog&) = delete;
        SettingsCatalog(SettingsCatalog&&) = default;
        SettingsCatalog& operator=(SettingsCatalog&&) = default;

        // Serialize `settings` to settings.json at `path`.
        void write(const std::string& path, const SimSettings& settings);

        // Parse settings.json from `path`, keeping the worldGeneration subtree.
        void load_from_file(const std::string& path);

        // Patch the gravity fields of an EXISTING settings.json in place (F6:
        // the save path copies the init-time file, then stamps the CURRENT
        // runtime gravity over it — a tilted world reloads tilted).
        static void patch_gravity(const std::string& path, float gravity_x, float gravity_y);

        // Patch the field-module runtime G of an EXISTING settings.json (F11:
        // the save path stamps the CURRENT runtime G over the init-time value).
        static void patch_field_gravity_g(const std::string& path, float g);
        bool is_loaded() const { return m_loaded; }

        // SimSettings with generationSettings.json pointing into the owned string.
        SimSettings get_sim_settings() const;

    private:
        bool m_loaded = false;
        SimSettings m_settings{};
        std::string m_worldgen_json;
    };
}
