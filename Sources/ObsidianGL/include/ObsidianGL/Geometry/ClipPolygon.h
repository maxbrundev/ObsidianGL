#pragma once

#include <cstdint>

#include "ObsidianGL/Geometry/ClipVertex.h"

namespace ObsidianGL::Geometry
{
	constexpr uint8_t MAX_CLIP_VERTICES = 12;

	struct ClipPolygon
	{
		alignas(32) ClipVertex Vertices[MAX_CLIP_VERTICES];
		uint8_t VertexCount = 0;
	};
}
