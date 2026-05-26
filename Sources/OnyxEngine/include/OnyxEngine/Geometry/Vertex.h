#pragma once

#include <cstddef>
#include <functional>

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Geometry
{
	struct Vertex
	{
		glm::vec3 Position;
		glm::vec4 Color;
		glm::vec3 Normal;
		glm::vec2 TexCoord;

		bool operator==(const Vertex& p_other) const
		{
			return Position == p_other.Position
			    && Normal == p_other.Normal
			    && TexCoord == p_other.TexCoord;
		}
	};
}

template<>
struct std::hash<OnyxEngine::Geometry::Vertex>
{
	std::size_t operator()(const OnyxEngine::Geometry::Vertex& p_vertex) const noexcept
	{
		auto hashCombine = [](std::size_t p_seed, float p_value)
		{
			std::size_t hash = std::hash<float>{}(p_value);

			return p_seed ^ (hash + 0x9e3779b9 + (p_seed << 6) + (p_seed >> 2));
		};

		std::size_t seed = 0;
		seed = hashCombine(seed, p_vertex.Position.x);
		seed = hashCombine(seed, p_vertex.Position.y);
		seed = hashCombine(seed, p_vertex.Position.z);
		seed = hashCombine(seed, p_vertex.TexCoord.x);
		seed = hashCombine(seed, p_vertex.TexCoord.y);
		seed = hashCombine(seed, p_vertex.Normal.x);
		seed = hashCombine(seed, p_vertex.Normal.y);
		seed = hashCombine(seed, p_vertex.Normal.z);

		return seed;
	}
};
