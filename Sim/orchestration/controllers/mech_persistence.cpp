#include "orchestration/controllers/mech_persistence.h"

#include <fstream>
#include <nlohmann/json.hpp>
#include "gcore/log_macro.h"

namespace particle_craft::orchestration::mech_persistence
{
	using nlohmann::json;
	namespace mech = physics_engine::mech;

	// v4 (mech v2 step 4): the aperture is the CIRCLE of design §7 — the
	// transitional v3 rect is gone; theta0 is a real creation parameter.
	// v3 (and older) is rejected (no migration).
	static constexpr int SCHEMA_VERSION = 4;

	bool write(const std::filesystem::path& file,
	           const std::vector<mech::MechBodyHost>& bodies,
	           const std::vector<uint16_t>& tombstones,
	           int next_object_id)
	{
		json doc;
		doc["version"] = SCHEMA_VERSION;
		doc["next_object_id"] = next_object_id;
		json jbodies = json::array();
		for (const mech::MechBodyHost& b : bodies) {
			if (b.id == 0) continue;
			if (b.dying != 0) continue;   // condemned bodies do not travel (M5)
			json jb = { {"id", b.id}, {"anchor_mask", b.anchor_mask},
				{"type_front", b.type_id[0]}, {"type_back", b.type_id[1]},
				{"x", b.world_x}, {"y", b.world_y},
				{"orientation_raw", b.orientation_raw},
				{"tracked_id", b.tracked_id} };
			if (b.has_aperture()) {
				jb["aperture_d"] = b.aperture_d;
			}
			if (b.drive.dof != mech::MECH_DRIVE_NONE) {
				jb["drive"] = { {"dof", b.drive.dof},
					{"target", b.drive.target}, {"gain", b.drive.gain} };
			}
			// Spark (docs/spark_plug_plan.md §5): an OPTIONAL key like the drive —
			// the schema version stays 4 (absent = off; an older reader drops it).
			if (b.spark.energy_q != 0u) {
				jb["spark"] = { {"energy_q", b.spark.energy_q},
					{"remaining", b.spark.remaining} };
			}
			jbodies.push_back(std::move(jb));
		}
		doc["bodies"] = std::move(jbodies);
		doc["tombstones"] = tombstones;

		std::ofstream out(file);
		if (!out) {
			LOG_ERROR("mech_persistence::write: cannot open " + file.string());
			return false;
		}
		out << doc.dump(1, '\t') << '\n';
		return static_cast<bool>(out);
	}

	bool read(const std::filesystem::path& file,
	          std::vector<mech::MechBodyHost>& bodies,
	          std::vector<uint16_t>& tombstones,
	          int& next_object_id)
	{
		std::error_code ec;
		if (!std::filesystem::exists(file, ec)) {
			return true;   // absent = empty registry (dormant), like reactions.json
		}
		try {
			std::ifstream in(file);
			if (!in) {
				LOG_ERROR("mech_persistence::read: cannot open " + file.string());
				return false;
			}
			const json doc = json::parse(in);
			if (doc.value("version", 0) != SCHEMA_VERSION) {
				LOG_ERROR("mech_persistence::read: unsupported version in " + file.string()
					+ " (mech v2 reads schema 4 only; older files are not migrated)");
				return false;
			}
			next_object_id = doc.value("next_object_id", 1);
			for (const json& jb : doc.value("bodies", json::array())) {
				mech::MechBodyHost b;
				b.id = jb.at("id").get<int>();
				b.anchor_mask = jb.at("anchor_mask").get<uint32_t>();
				b.type_id[0] = jb.at("type_front").get<int>();
				b.type_id[1] = jb.at("type_back").get<int>();
				b.world_x = jb.at("x").get<double>();
				b.world_y = jb.at("y").get<double>();
				b.orientation_raw = jb.value("orientation_raw", 0u);
				b.tracked_id = static_cast<uint16_t>(jb.at("tracked_id").get<unsigned>());
				b.aperture_d = jb.value("aperture_d", 0.0);
				if (jb.contains("drive")) {
					const json& jd = jb.at("drive");
					b.drive.dof = jd.at("dof").get<uint32_t>();
					b.drive.target = jd.at("target").get<float>();
					b.drive.gain = jd.at("gain").get<float>();
				}
				if (jb.contains("spark")) {
					const json& js = jb.at("spark");
					b.spark.energy_q = js.at("energy_q").get<uint32_t>();
					b.spark.remaining = js.value("remaining", 0);
					if (b.spark.remaining < 0) b.spark.remaining = 0;
				}
				bodies.push_back(b);
			}
			for (const json& jt : doc.value("tombstones", json::array())) {
				tombstones.push_back(static_cast<uint16_t>(jt.get<unsigned>()));
			}
			return true;
		}
		catch (const std::exception& e) {
			LOG_ERROR(std::string("mech_persistence::read: parse failed: ") + e.what());
			return false;
		}
	}
}
