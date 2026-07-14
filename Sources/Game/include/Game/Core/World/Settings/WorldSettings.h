#pragma once

namespace Game::Core::World::Settings
{
	constexpr int CHUNK_SIZE = 16;
	constexpr int CHUNK_HEIGHT = 128;

	constexpr int WORLD_SEED = 1337;

	constexpr float CONTINENT_FREQUENCY = 0.0028f;
	constexpr float DETAIL_FREQUENCY = 0.02f;
	constexpr float DETAIL_AMPLITUDE = 4.0f;

	constexpr float MOUNTAIN_MASK_FREQUENCY = 0.0045f;
	constexpr float MOUNTAIN_RIDGE_FREQUENCY = 0.009f;
	constexpr float MOUNTAIN_HEIGHT = 52.0f;
	constexpr int MOUNTAIN_STONE_LINE = 68;

	constexpr float RIVER_FREQUENCY = 0.004f;
	constexpr float RIVER_WARP_FREQUENCY = 0.01f;
	constexpr float RIVER_WARP_STRENGTH = 35.0f;
	constexpr float RIVER_CORE = 0.03f;
	constexpr float RIVER_BANK = 0.10f;
	constexpr int RIVER_BED = 35;

	constexpr float TEMPERATURE_FREQUENCY = 0.0035f;
	constexpr float HUMIDITY_FREQUENCY = 0.004f;

	constexpr int WATER_LEVEL = 40;
	constexpr float WATER_ALPHA = 0.55f;

	constexpr int FILLER_DEPTH = 3;
	constexpr int FILLER_DEPTH_UNDERWATER = 5;

	constexpr float CAVE_TUNNEL_FREQUENCY = 0.012f;
	constexpr float CAVE_TUNNEL_THRESHOLD = 0.05f;
	constexpr float CAVE_VERTICAL_SQUASH = 1.6f;
	constexpr float CAVE_THICKNESS_FREQUENCY = 0.008f;
	constexpr float CAVERN_FREQUENCY = 0.02f;
	constexpr float CAVERN_THRESHOLD = 0.45f;
	constexpr int CAVERN_MAX_Y = 48;
	constexpr int CAVERN_MIN_Y = 8;
	constexpr int CAVE_MIN_Y = 2;
	constexpr int CAVE_WATER_ROOF = 6;
	constexpr int CAVE_SURFACE_TAPER = 8;

	constexpr float ORE_FREQUENCY = 0.09f;
	constexpr float COAL_ORE_THRESHOLD = 0.70f;
	constexpr float IRON_ORE_THRESHOLD = 0.72f;
	constexpr int IRON_ORE_MAX_Y = 64;
	constexpr float GOLD_ORE_THRESHOLD = 0.85f;
	constexpr int GOLD_ORE_MAX_Y = 28;

	constexpr float TREE_DENSITY_FOREST = 0.055f;
	constexpr float TREE_DENSITY_PLAINS = 0.006f;
	constexpr int TREE_TRUNK_MIN = 4;
	constexpr int TREE_TRUNK_MAX = 7;
	constexpr int TREE_CANOPY_RADIUS = 2;
	constexpr int TREE_MARGIN = TREE_CANOPY_RADIUS;

	constexpr int RENDER_DISTANCE = 6;

	constexpr float TINT_TOP = 1.0f;
	constexpr float TINT_BOT = 0.5f;
	constexpr float TINT_NS = 0.8f;
	constexpr float TINT_EW = 0.6f;
}
