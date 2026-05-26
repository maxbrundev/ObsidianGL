#pragma once

namespace Game::Core::World::Settings
{
	constexpr int CHUNK_SIZE = 16;
	constexpr int CHUNK_HEIGHT = 64;

	constexpr float TREE_DENSITY = 0.03f;
	constexpr int TREE_TRUNK_MIN = 4;
	constexpr int TREE_TRUNK_MAX = 7;
	constexpr int TREE_CANOPY_RADIUS = 2;
	constexpr int TREE_MARGIN = TREE_CANOPY_RADIUS;

	constexpr int WATER_LEVEL = 20;
	constexpr float WATER_DENSITY = 1.0f;
	constexpr float WATER_ALPHA = 0.55f;

	constexpr float CAVE_DENSITY = 1.0f;
	constexpr float CAVE_FREQUENCY = 0.02f;
	constexpr float CAVE_THRESHOLD = 0.07f;
	constexpr int CAVE_MIN_Y = 2;
	constexpr int CAVE_MAX_Y_OFFSET = 5;

	constexpr int RENDER_DISTANCE = 6;

	constexpr float TINT_TOP = 1.0f;
	constexpr float TINT_BOT = 0.5f;
	constexpr float TINT_NS = 0.8f;
	constexpr float TINT_EW = 0.6f;
}
