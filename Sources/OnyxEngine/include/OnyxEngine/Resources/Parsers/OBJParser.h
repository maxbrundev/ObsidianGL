#pragma once

#include <string>
#include <tuple>
#include <vector>

#include <glm/vec2.hpp>
#include <glm/vec3.hpp>

#include "OnyxEngine/Resources/Parsers/MaterialData.h"
#include "OnyxEngine/Geometry/Vertex.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Resources
{
	class Mesh;
}

namespace OnyxEngine::Resources::Parsers
{
	class ONYXENGINE_API OBJParser
	{
	public:
		bool LoadOBJ(const std::string& p_filePath, std::vector<Mesh*>& p_meshes, std::vector<MaterialData>& p_materialsData);

	private:
		bool ParseFile(const std::string& p_filePath, std::vector<Mesh*>& p_meshes, std::vector<MaterialData>& p_materialsData);

		template<typename T>
		void ParseLine(const std::string_view& p_line, const std::string_view& p_format, std::vector<T>& p_values);

		void ParseIndices(const std::string_view& p_line, std::vector<std::tuple<uint32_t, uint32_t, uint32_t>>& p_indices);

	private:
		std::string m_directory;
		std::vector<std::tuple<int, int, int>> m_indicesBuffer;
	};

	template <typename T>
	void OBJParser::ParseLine(const std::string_view& p_line, const std::string_view& p_format, std::vector<T>& p_values)
	{
		T result{};

		if constexpr (sizeof(T) / sizeof(float) == 2)
		{
			sscanf(p_line.data(), p_format.data(), &result.x, &result.y);
		}
		else
		{
			sscanf(p_line.data(), p_format.data(), &result.x, &result.y, &result.z);
		}

		p_values.emplace_back(std::move(result));
	}
}
