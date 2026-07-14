#pragma once

#include <vector>

#include <OnyxRendering/Geometry/Vertex.h>

namespace Game::Core::Mesh
{
	struct ChunkMeshData
	{
		std::vector<OnyxRendering::Geometry::Vertex> OpaqueVertices;
		std::vector<OnyxRendering::Geometry::Vertex> WaterVertices;
	};
}
