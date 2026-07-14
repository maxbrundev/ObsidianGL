#pragma once

#include <algorithm>
#include <cstdint>
#include <vector>


#include "ObsidianGL/Buffers/FrameBuffer.h"
#include "ObsidianGL/Graphics/Color.h"
#include "ObsidianGL/Rasterization/Tiling/BinnedPrimitive.h"
#include "ObsidianGL/Rasterization/Tiling/RasterizeCallback.h"
#include "ObsidianGL/Threading/ThreadPool.h"

namespace ObsidianGL::Rasterization::Tiling
{
	static constexpr uint32_t TILE_SIZE = 64;

	struct TileReference
	{
		uint32_t DrawIndex;
		uint32_t PrimitiveIndex;

		bool operator<(const TileReference& p_other) const
		{
			if (DrawIndex != p_other.DrawIndex)
			{
				return DrawIndex < p_other.DrawIndex;
			}

			return PrimitiveIndex < p_other.PrimitiveIndex;
		}
	};

	struct TileRasterizer
	{
		uint32_t NumTilesX = 0;
		uint32_t NumTilesY = 0;
		uint32_t TotalTiles = 0;
		uint32_t FrameBufferWidth = 0;
		uint32_t FrameBufferHeight = 0;

		std::vector<std::vector<TileReference>> TileBins;
		std::vector<uint32_t> ActiveTiles;

		Threading::ThreadPool Pool;

		bool Initialized = false;

		bool DebugEnabled = false;
		bool DebugDrawGrid = true;
		bool DebugDrawTriangleCount = true;
		uint32_t DebugGridColor = 0 << 24 | 255 << 16 | 0 << 8 | 255;
		std::vector<bool> DebugTileVisible;

		TileRasterizer() = default;

		~TileRasterizer()
		{
			Destroy();
		}

		void Initialize(uint32_t p_frameBufferWidth, uint32_t p_frameBufferHeight, uint32_t p_threadCount)
		{
			FrameBufferWidth = p_frameBufferWidth;
			FrameBufferHeight = p_frameBufferHeight;
			NumTilesX = (p_frameBufferWidth + TILE_SIZE - 1) / TILE_SIZE;
			NumTilesY = (p_frameBufferHeight + TILE_SIZE - 1) / TILE_SIZE;
			TotalTiles = NumTilesX * NumTilesY;

			TileBins.resize(TotalTiles);
			ActiveTiles.reserve(TotalTiles);
			DebugTileVisible.assign(TotalTiles, true);

			if (p_threadCount > 1)
			{
				Pool.Initialize(p_threadCount - 1);
			}

			Initialized = true;
		}

		void Destroy()
		{
			if (Initialized)
			{
				Pool.Destroy();
				TileBins.clear();
				ActiveTiles.clear();
				DebugTileVisible.clear();
				Initialized = false;
			}
		}

		void Resize(uint32_t p_frameBufferWidth, uint32_t p_frameBufferHeight)
		{
			FrameBufferWidth = p_frameBufferWidth;
			FrameBufferHeight = p_frameBufferHeight;

			uint32_t newTilesX = (p_frameBufferWidth + TILE_SIZE - 1) / TILE_SIZE;
			uint32_t newTilesY = (p_frameBufferHeight + TILE_SIZE - 1) / TILE_SIZE;

			if (newTilesX != NumTilesX || newTilesY != NumTilesY)
			{
				NumTilesX = newTilesX;
				NumTilesY = newTilesY;
				TotalTiles = NumTilesX * NumTilesY;
				TileBins.resize(TotalTiles);
				ActiveTiles.reserve(TotalTiles);
				DebugTileVisible.assign(TotalTiles, true);
			}
		}

		void ClearBins()
		{
			for (uint32_t i = 0; i < TotalTiles; ++i)
			{
				TileBins[i].clear();
			}
		}

		void Flush(RasterizeCallback p_callback, ObsidianGL::Buffers::ColorBuffer* p_colorBuffer)
		{

			ActiveTiles.clear();

			for (uint32_t i = 0; i < TotalTiles; ++i)
			{
				if (!TileBins[i].empty() && (!DebugEnabled || DebugTileVisible[i]))
				{
					ActiveTiles.push_back(i);
				}
			}

			if (!ActiveTiles.empty())
			{
				uint32_t numActive = static_cast<uint32_t>(ActiveTiles.size());

				auto processTile = [this, p_callback](uint32_t p_taskIndex)
					{

						uint32_t tileIndex = ActiveTiles[p_taskIndex];

						uint32_t tileX = tileIndex % NumTilesX;
						uint32_t tileY = tileIndex / NumTilesX;

						int32_t tileMinX = static_cast<int32_t>(tileX * TILE_SIZE);
						int32_t tileMinY = static_cast<int32_t>(tileY * TILE_SIZE);
						int32_t tileMaxX = std::min(tileMinX + static_cast<int32_t>(TILE_SIZE) - 1, static_cast<int32_t>(FrameBufferWidth - 1));
						int32_t tileMaxY = std::min(tileMinY + static_cast<int32_t>(TILE_SIZE) - 1, static_cast<int32_t>(FrameBufferHeight - 1));

						for (const TileReference& reference : TileBins[tileIndex])
						{
							p_callback(reference.PrimitiveIndex, tileMinX, tileMinY, tileMaxX, tileMaxY);
						}
					};

				if (Pool.GetThreadCount() > 0)
				{
					Pool.ParallelFor(numActive, processTile);
				}
				else
				{
					for (uint32_t i = 0; i < numActive; ++i)
					{
						processTile(i);
					}
				}
			}

			if (DebugEnabled && p_colorBuffer)
			{
				DrawDebugOverlay(p_colorBuffer);
			}

			ClearBins();
		}

		void SetDebugEnabled(bool p_enabled) { DebugEnabled = p_enabled; }
		void SetDebugGridVisible(bool p_visible) { DebugDrawGrid = p_visible; }
		void SetDebugTriangleCountVisible(bool p_visible) { DebugDrawTriangleCount = p_visible; }

		void SetDebugGridColor(uint8_t p_r, uint8_t p_g, uint8_t p_b, uint8_t p_a)
		{
			DebugGridColor = (static_cast<uint32_t>(p_r) << 24) | (static_cast<uint32_t>(p_g) << 16) | (static_cast<uint32_t>(p_b) << 8) | static_cast<uint32_t>(p_a);
		}

		void SetTileVisible(uint32_t p_tileX, uint32_t p_tileY, bool p_visible)
		{
			if (p_tileX < NumTilesX && p_tileY < NumTilesY)
			{
				DebugTileVisible[p_tileY * NumTilesX + p_tileX] = p_visible;
			}
		}

		void SetAllTilesVisible(bool p_visible)
		{
			for (uint32_t i = 0; i < TotalTiles; ++i)
			{
				DebugTileVisible[i] = p_visible;
			}
		}

		void SetTileRangeVisible(uint32_t p_minTileX, uint32_t p_minTileY, uint32_t p_maxTileX, uint32_t p_maxTileY, bool p_visible)
		{
			p_maxTileX = std::min(p_maxTileX, NumTilesX - 1);
			p_maxTileY = std::min(p_maxTileY, NumTilesY - 1);

			for (uint32_t tileY = p_minTileY; tileY <= p_maxTileY; ++tileY)
			{
				for (uint32_t tileX = p_minTileX; tileX <= p_maxTileX; ++tileX)
				{
					DebugTileVisible[tileY * NumTilesX + tileX] = p_visible;
				}
			}
		}

	private:
		void DrawDebugOverlay(ObsidianGL::Buffers::ColorBuffer* p_colorBuffer)
		{
			if (DebugDrawTriangleCount)
			{
				uint32_t maxCount = 1;

				for (uint32_t i = 0; i < TotalTiles; ++i)
				{
					uint32_t count = static_cast<uint32_t>(TileBins[i].size());

					if (count > maxCount)
					{
						maxCount = count;
					}
				}

				for (uint32_t tileY = 0; tileY < NumTilesY; ++tileY)
				{
					for (uint32_t tileX = 0; tileX < NumTilesX; ++tileX)
					{
						uint32_t tileIndex = tileY * NumTilesX + tileX;
						uint32_t count = static_cast<uint32_t>(TileBins[tileIndex].size());

						if (count == 0)
						{
							continue;
						}

						float heat = static_cast<float>(count) / static_cast<float>(maxCount);

						uint8_t r = static_cast<uint8_t>(heat * 255.0f);
						uint8_t b = static_cast<uint8_t>((1.0f - heat) * 255.0f);

						int32_t tileMinX = static_cast<int32_t>(tileX * TILE_SIZE);
						int32_t tileMinY = static_cast<int32_t>(tileY * TILE_SIZE);
						int32_t tileMaxX = std::min(tileMinX + static_cast<int32_t>(TILE_SIZE) - 1, static_cast<int32_t>(FrameBufferWidth - 1));
						int32_t tileMaxY = std::min(tileMinY + static_cast<int32_t>(TILE_SIZE) - 1, static_cast<int32_t>(FrameBufferHeight - 1));

						for (int32_t y = tileMinY; y <= tileMaxY; ++y)
						{
							RGBA8* row = p_colorBuffer->GetRow(static_cast<uint32_t>(y));

							for (int32_t x = tileMinX; x <= tileMaxX; ++x)
							{
								uint32_t existing = row[x];
								uint8_t existingR = (existing >> 24) & 0xFF;
								uint8_t existingG = (existing >> 16) & 0xFF;
								uint8_t existingB = (existing >> 8) & 0xFF;
								uint8_t existingA = existing & 0xFF;

								uint8_t finalR = static_cast<uint8_t>((existingR * 3 + r) >> 2);
								uint8_t finalG = static_cast<uint8_t>((existingG * 3 + 0) >> 2);
								uint8_t finalB = static_cast<uint8_t>((existingB * 3 + b) >> 2);

								row[x] = (static_cast<uint32_t>(finalR) << 24) | (static_cast<uint32_t>(finalG) << 16) | (static_cast<uint32_t>(finalB) << 8) | static_cast<uint32_t>(existingA);
							}
						}

						if (!DebugTileVisible[tileIndex])
						{
							for (int32_t y = tileMinY; y <= tileMaxY; ++y)
							{
								RGBA8* row = p_colorBuffer->GetRow(static_cast<uint32_t>(y));

								for (int32_t x = tileMinX; x <= tileMaxX; ++x)
								{
									uint32_t existing = row[x];
									uint8_t existingR = (existing >> 24) & 0xFF;
									uint8_t existingG = (existing >> 16) & 0xFF;
									uint8_t existingB = (existing >> 8) & 0xFF;
									uint8_t existingA = existing & 0xFF;

									row[x] = (static_cast<uint32_t>(existingR >> 2) << 24) | (static_cast<uint32_t>(existingG >> 2) << 16) | (static_cast<uint32_t>(existingB >> 2) << 8) | static_cast<uint32_t>(existingA);
								}
							}
						}
					}
				}
			}

			if (DebugDrawGrid)
			{
				for (uint32_t tileX = 0; tileX <= NumTilesX; ++tileX)
				{
					int32_t x = std::min(static_cast<int32_t>(tileX * TILE_SIZE), static_cast<int32_t>(FrameBufferWidth - 1));

					for (uint32_t y = 0; y < FrameBufferHeight; ++y)
					{
						p_colorBuffer->GetRow(y)[x] = DebugGridColor;
					}
				}

				for (uint32_t tileY = 0; tileY <= NumTilesY; ++tileY)
				{
					uint32_t y = std::min(tileY * TILE_SIZE, FrameBufferHeight - 1);
					RGBA8* row = p_colorBuffer->GetRow(y);

					for (uint32_t x = 0; x < FrameBufferWidth; ++x)
					{
						row[x] = DebugGridColor;
					}
				}
			}
		}
	};
}
