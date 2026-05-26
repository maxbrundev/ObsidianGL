#pragma once

#include <vector>

#include <OnyxEngine/Geometry/Vertex.h>

namespace Game::Core::Mesh
{
	struct ChunkMeshData
	{
		std::vector<OnyxEngine::Geometry::Vertex> OpaqueVertices;
		std::vector<OnyxEngine::Geometry::Vertex> WaterVertices;
	};
}
