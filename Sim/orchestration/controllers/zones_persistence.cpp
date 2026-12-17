#include "orchestration/controllers/zones_persistence.h"

#include <fstream>
#include <nlohmann/json.hpp>
#include "gcore/log_macro.h"

namespace particle_craft::orchestration::zones_persistence
{
	using nlohmann::json;
	namespace zones = physics_engine::zones;

	static constexpr int SCHEMA_VERSION = 1;

	bool write(const std::filesystem::path& file,
	           const std::vector<zones::ZoneHost>& zone_list,
	           int next_zone_id, uint32_t clock)
	{
		json doc;
		doc["version"] = SCHEMA_VERSION;
		doc["next_zone_id"] = next_zone_id;
		doc["clock"] = clock;
		json jzones = json::array();
		for (const zones::ZoneHost& z : zone_list) {
			if (z.id == 0) continue;
			json jentries = json::array();
			for (int e = 0; e < z.entry_count; ++e) {
				jentries.push_back({ {"type", z.entries[e].type_id},
					{"density", z.entries[e].density} });
			}
			jzones.push_back({
				{"id", z.id}, {"kind", z.kind}, {"layer", z.layer}, {"slot", z.slot},
				{"enabled", z.enabled}, {"period", z.period}, {"phase", z.phase},
				{"x1", z.x1}, {"y1", z.y1}, {"x2", z.x2}, {"y2", z.y2},
				{"velocity_x", z.velocity_x}, {"velocity_y", z.velocity_y},
				{"thermal_speed", z.thermal_speed},
				{"buffer_temperature", z.buffer_temperature},
				{"entries", std::move(jentries)},
				{"born_total", z.born_total}, {"removed_total", z.removed_total} });
		}
		doc["zones"] = std::move(jzones);

		std::ofstream out(file);
		if (!out) {
			LOG_ERROR("zones_persistence::write: cannot open " + file.string());
			return false;
		}
		// Full float precision is nlohmann's default (shortest round-trip).
		out << doc.dump(1, '\t') << '\n';
		return static_cast<bool>(out);
	}

	bool read(const std::filesystem::path& file,
	          std::vector<zones::ZoneHost>& zone_list,
	          int& next_zone_id, uint32_t& clock)
	{
		std::error_code ec;
		if (!std::filesystem::exists(file, ec)) {
			return true;   // absent = no zones (dormant), like mech.json
		}
		try {
			std::ifstream in(file);
			if (!in) {
				LOG_ERROR("zones_persistence::read: cannot open " + file.string());
				return false;
			}
			const json doc = json::parse(in);
			if (doc.value("version", 0) != SCHEMA_VERSION) {
				LOG_ERROR("zones_persistence::read: unsupported version in " + file.string());
				return false;
			}
			next_zone_id = doc.value("next_zone_id", 1);
			clock = doc.value("clock", 0u);
			for (const json& jz : doc.value("zones", json::array())) {
				zones::ZoneHost z;
				z.id = jz.at("id").get<int>();
				z.kind = jz.at("kind").get<uint32_t>();
				z.layer = jz.at("layer").get<int>();
				z.slot = jz.value("slot", -1);
				z.enabled = jz.value("enabled", 1);
				z.period = jz.at("period").get<int>();
				z.phase = jz.value("phase", 0u);
				z.x1 = jz.at("x1").get<double>();
				z.y1 = jz.at("y1").get<double>();
				z.x2 = jz.at("x2").get<double>();
				z.y2 = jz.at("y2").get<double>();
				z.velocity_x = jz.value("velocity_x", 0.0f);
				z.velocity_y = jz.value("velocity_y", 0.0f);
				z.thermal_speed = jz.value("thermal_speed", 0.0f);
				z.buffer_temperature = jz.value("buffer_temperature", 0.0f);
				z.entry_count = 0;
				for (const json& je : jz.value("entries", json::array())) {
					if (z.entry_count >= zones::zcfg::MAX_ENTRIES) {
						LOG_ERROR("zones_persistence::read: zone " + std::to_string(z.id)
							+ " carries more entries than the registry holds");
						return false;
					}
					z.entries[z.entry_count].type_id = je.at("type").get<int>();
					z.entries[z.entry_count].density = je.at("density").get<float>();
					++z.entry_count;
				}
				z.born_total = jz.value("born_total", 0ull);
				z.removed_total = jz.value("removed_total", 0ull);
				zone_list.push_back(z);
			}
			return true;
		}
		catch (const std::exception& e) {
			LOG_ERROR(std::string("zones_persistence::read: parse failed: ") + e.what());
			return false;
		}
	}
}
