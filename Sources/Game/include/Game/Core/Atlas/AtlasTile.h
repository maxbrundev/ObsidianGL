#pragma once

namespace Game::Core::Atlas
{
	constexpr int ATLAS_COLS = 16;
	constexpr int ATLAS_ROWS = 16;
	constexpr float ATLAS_TILE_U = 1.0f / static_cast<float>(ATLAS_COLS);
	constexpr float ATLAS_TILE_V = 1.0f / static_cast<float>(ATLAS_ROWS);
	constexpr float ATLAS_PADDING = 0.001f;

	struct AtlasTile
	{
		int Col;
		int Row;

		float U0() const { return static_cast<float>(Col) * ATLAS_TILE_U + ATLAS_PADDING; }
		float V0() const { return static_cast<float>(Row) * ATLAS_TILE_V + ATLAS_PADDING; }
		float U1() const { return static_cast<float>(Col + 1) * ATLAS_TILE_U - ATLAS_PADDING; }
		float V1() const { return static_cast<float>(Row + 1) * ATLAS_TILE_V - ATLAS_PADDING; }
	};
}
