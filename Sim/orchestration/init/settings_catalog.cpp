#include "orchestration/init/settings_catalog.h"

#include <nlohmann/json.hpp>
#include <fstream>
#include <stdexcept>

namespace particle_craft::settings
{
    static constexpr int SETTINGS_VERSION = 1;

    // Shape check for the worldGeneration subtree ({"strategy":..., "params":{...}}).
    // Shared by write (client JSON) and load (file JSON): a malformed tree fails
    // HERE — at init / at load — never later as a mystery inside the factory.
    static void validateWorldGen(const nlohmann::json& wg)
    {
        wg.at("strategy").get<std::string>();
        if (!wg.at("params").is_object()) {
            throw std::runtime_error("SettingsCatalog: worldGeneration.params must be a JSON object");
        }
    }

    void SettingsCatalog::write(const std::string& path, const SimSettings& s)
    {
        nlohmann::json j;
        j["version"]                    = SETTINGS_VERSION;
        j["gravity"]                    = s.physicsSettings.gravity;
        j["gravityX"]                   = s.physicsSettings.gravityX;
        // Visual settings left the file with G1: they are client display
        // preferences passed at SimAPI_RegisterUnityRender, not world state.
        j["invisibleHaloDomainsMargin"] = s.generalSettings.invisibleHaloDomainsMargin;
        j["simulateTwoLayers"]          = s.generalSettings.simulateTwoLayers;
        j["activeDomainsMaxCount"]      = s.generalSettings.activeDomainsMaxCount;
        j["openBoundary"]               = s.generalSettings.openBoundary;
        // F11/F12 field module (persisted per F11-R12): three subtrees with
        // explicit `enabled` flags — the old flat "fieldModule" dissolved (D8).
        j["fields"] = {
            { "cellsPerDomainAxis", s.physicsSettings.fields.cellsPerDomainAxis },
        };
        j["intermolecularGravity"] = {
            { "enabled",  s.physicsSettings.intermolecularGravity.enabled },
            { "initialG", s.physicsSettings.intermolecularGravity.initialG },
            { "epsSoft",  s.physicsSettings.intermolecularGravity.epsSoft },
            { "lawP",     s.physicsSettings.intermolecularGravity.lawP },
        };
        j["coulomb"] = {
            { "enabled", s.physicsSettings.coulomb.enabled },
            { "rPair",   s.physicsSettings.coulomb.rPair },
        };
        // E1 energy buffers (persisted like the field module: explicit subtree).
        j["energyBuffers"] = {
            { "enabled",      s.physicsSettings.energy.enabled },
            { "exchangeBeta", s.physicsSettings.energy.exchangeBeta },
        };
        // Bond links (persisted like the field module: explicit subtree).
        j["bonds"] = {
            { "enabled",        s.physicsSettings.bond.enabled },
            { "formation",      s.physicsSettings.bond.formation },
        };

        // worldGeneration arrives as one JSON string (wire format == this file's
        // subtree). Parse + validate, then nest — normalized, so the file stays
        // human-readable and malformed client JSON fails the init, not a later load.
        if (s.generationSettings.json == nullptr) {
            throw std::runtime_error("SettingsCatalog::write: generationSettings.json is null");
        }
        nlohmann::json wg = nlohmann::json::parse(s.generationSettings.json);
        validateWorldGen(wg);
        j["worldGeneration"] = std::move(wg);

        std::ofstream out(path);
        if (!out) {
            throw std::runtime_error("SettingsCatalog::write: cannot open " + path);
        }
        out << j.dump(2);
    }

    void SettingsCatalog::load_from_file(const std::string& path)
    {
        std::ifstream in(path);
        if (!in) {
            throw std::runtime_error("SettingsCatalog::load_from_file: cannot open " + path);
        }

        nlohmann::json j;
        in >> j;

        m_settings = SimSettings{};
        m_settings.physicsSettings.gravity                  = j.at("gravity").get<float>();
        // Optional (F6): pre-vector saves have no gravityX -> load as 0.
        m_settings.physicsSettings.gravityX                 = j.value("gravityX", 0.0f);
        // Visual fields (particleSize/viewedDomainsMaxCount/renderMargin) may be
        // present in pre-G1 files — ignored (client-side, arrive at register time).
        m_settings.generalSettings.invisibleHaloDomainsMargin = j.at("invisibleHaloDomainsMargin").get<int>();
        m_settings.generalSettings.simulateTwoLayers        = j.at("simulateTwoLayers").get<int>();
        m_settings.generalSettings.activeDomainsMaxCount    = j.at("activeDomainsMaxCount").get<int>();
        // Optional: pre-open-boundary saves load as the closed world.
        m_settings.generalSettings.openBoundary             = j.value("openBoundary", 0);
        // F11/F12 field module. New format = three subtrees with explicit
        // `enabled` flags. Absence of all three = fully dormant (all disabled).
        auto& phys = m_settings.physicsSettings;
        if (j.contains("fields") || j.contains("intermolecularGravity") || j.contains("coulomb")) {
            if (j.contains("fields")) {
                const auto& f = j.at("fields");
                phys.fields.cellsPerDomainAxis = f.value("cellsPerDomainAxis", 0);
            }
            if (j.contains("intermolecularGravity")) {
                const auto& g = j.at("intermolecularGravity");
                phys.intermolecularGravity.enabled  = g.value("enabled", 0);
                phys.intermolecularGravity.initialG = g.value("initialG", 0.0f);
                phys.intermolecularGravity.epsSoft  = g.value("epsSoft", 0.0f);
                phys.intermolecularGravity.lawP     = g.value("lawP", 0);
            }
            if (j.contains("coulomb")) {
                const auto& c = j.at("coulomb");
                phys.coulomb.enabled = c.value("enabled", 0);
                phys.coulomb.rPair   = c.value("rPair", 0.0f);
            }
        } else if (j.contains("fieldModule")) {
            // (energy buffers cannot appear in a legacy fieldModule save —
            // handled by the independent subtree below)
            // Legacy flat subtree (pre-D8 saves): map onto the three structs,
            // resolving the old zero-means-default knobs to VALID numbers so the
            // init validation (FieldsController) passes for an enabled feature.
            // Legacy defaults mirror fields_config.h (K 24, epsSoft 12.5, lawP 2,
            // rPair 6.0) and the old "gravityG>0 / coulombRPair>0 = on" activation.
            const auto& fm = j.at("fieldModule");
            const float g_g      = fm.value("gravityG", 0.0f);
            const float g_eps    = fm.value("gravityEpsSoft", 0.0f);
            const int   g_lawp   = fm.value("gravityLawP", 0);
            const int   g_cells  = fm.value("cellsPerDomainAxis", 0);
            const float g_rpair  = fm.value("coulombRPair", 0.0f);

            phys.fields.cellsPerDomainAxis =
                (g_cells >= 8 && g_cells <= 32 && (g_cells % 2) == 0) ? g_cells : 24;
            phys.intermolecularGravity.enabled  = (g_g > 0.0f) ? 1 : 0;
            phys.intermolecularGravity.initialG = g_g;
            phys.intermolecularGravity.epsSoft  = (g_eps > 0.0f) ? g_eps : 12.5f;
            phys.intermolecularGravity.lawP     = (g_lawp == 1 || g_lawp == 2) ? g_lawp : 2;
            phys.coulomb.enabled = (g_rpair > 0.0f) ? 1 : 0;
            phys.coulomb.rPair   = (g_rpair > 0.0f && g_rpair <= 12.5f) ? g_rpair : 6.0f;
        }

        // E1 energy buffers: independent subtree; absence (pre-E1 saves) =
        // disabled with zeroed knobs — the legacy R7 path, bit-exact.
        if (j.contains("energyBuffers")) {
            const auto& e = j.at("energyBuffers");
            // Catalog v3 (Q&A-5): the global c moved into substances.json —
            // silently ignoring a stale key would apply a DIFFERENT c than
            // the file author intended. Loud reject, no migration path (Р1).
            if (e.contains("heatCapacity")) {
                throw std::runtime_error(
                    "settings.json: energyBuffers.heatCapacity no longer exists — "
                    "heat capacity is per-molecule ('c') in the substances catalog "
                    "since schema v3; remove the key");
            }
            phys.energy.enabled      = e.value("enabled", 0);
            phys.energy.exchangeBeta = e.value("exchangeBeta", 0.0f);
        }

        // Bond links: independent subtree; absence (pre-bond saves) = disabled —
        // no bond memory is allocated for the world. The schema-Б′ removal of
        // `rupture` / `thermalRupture` needs no read-side migration: unknown keys
        // in an older save are simply not consulted (the 2.5σ cut is always on and
        // the thermal channel no longer exists).
        if (j.contains("bonds")) {
            phys.bond.enabled   = j.at("bonds").value("enabled", 0);
            phys.bond.formation = j.at("bonds").value("formation", 0);
        }

        // The worldGeneration subtree IS the wire format — keep it verbatim;
        // the strategy factory parses it at Initialize.
        const auto& wg = j.at("worldGeneration");
        validateWorldGen(wg);
        m_worldgen_json = wg.dump();
        m_settings.generationSettings.json = nullptr;   // set per-call in get_sim_settings

        m_loaded = true;
    }

    void SettingsCatalog::patch_gravity(const std::string& path, float gravity_x, float gravity_y)
    {
        std::ifstream in(path);
        if (!in) {
            throw std::runtime_error("SettingsCatalog::patch_gravity: cannot open " + path);
        }
        nlohmann::json j;
        in >> j;
        in.close();

        j["gravity"]  = gravity_y;
        j["gravityX"] = gravity_x;

        std::ofstream out(path);
        if (!out) {
            throw std::runtime_error("SettingsCatalog::patch_gravity: cannot write " + path);
        }
        out << j.dump(2);
    }

    void SettingsCatalog::patch_field_gravity_g(const std::string& path, float g)
    {
        std::ifstream in(path);
        if (!in) {
            throw std::runtime_error("SettingsCatalog::patch_field_gravity_g: cannot open " + path);
        }
        nlohmann::json j;
        in >> j;
        in.close();

        if (!j.contains("intermolecularGravity")) {
            j["intermolecularGravity"] = nlohmann::json::object();
        }
        j["intermolecularGravity"]["initialG"] = g;

        std::ofstream out(path);
        if (!out) {
            throw std::runtime_error("SettingsCatalog::patch_field_gravity_g: cannot write " + path);
        }
        out << j.dump(2);
    }

    SimSettings SettingsCatalog::get_sim_settings() const
    {
        SimSettings s = m_settings;
        s.generationSettings.json = m_worldgen_json.c_str();
        return s;
    }
}
