#include "OnyxRendering/Resources/Parsers/OBJParser.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <numeric>
#include <sstream>
#include <unordered_map>

#include <glm/glm.hpp>

#include "OnyxRendering/Geometry/Vertex.h"
#include "OnyxRendering/Resources/Mesh.h"
#include "OnyxRendering/Resources/Parsers/MTLParser.h"

static std::string ExtractDirectory(const std::string& p_filePath)
{
	size_t lastSlash = p_filePath.find_last_of("/\\");

	if (lastSlash == std::string::npos)
	{
		return "";
	}

	return p_filePath.substr(0, lastSlash + 1);
}

bool OnyxRendering::Resources::Parsers::OBJParser::LoadOBJ(const std::string& p_filePath, std::vector<Mesh*>& p_meshes, std::vector<MaterialData>& p_materialsData)
{
	m_directory = ExtractDirectory(p_filePath);
	m_indicesBuffer.clear();

	return ParseFile(p_filePath, p_meshes, p_materialsData);
}

bool OnyxRendering::Resources::Parsers::OBJParser::ParseFile(const std::string& p_filePath, std::vector<Mesh*>& p_meshes, std::vector<MaterialData>& p_materialsData)
{
	std::ifstream file(p_filePath);

	if (!file)
	{
		return false;
	}

	std::stringstream buffer;
	buffer << file.rdbuf();
	file.close();

	std::stringstream parser(buffer.str());
	std::string line;

	std::vector<glm::vec3> tempVertices;
	std::vector<glm::vec2> tempUvs;
	std::vector<glm::vec3> tempNormals;

	struct Group
	{
		std::string MaterialName;
		std::vector<std::tuple<uint32_t, uint32_t, uint32_t>> Indices;
	};

	std::vector<Group> groups;
	Group currentGroup;
	currentGroup.MaterialName = "default";

	while (std::getline(parser, line))
	{
		if (line.empty() || line[0] == '#')
		{
			continue;
		}

		if (line.substr(0, 7) == "mtllib ")
		{
			p_materialsData = MTLParser::Parse(m_directory + line.substr(7));

			for (auto& materialData : p_materialsData)
			{
				if (!materialData.DiffuseTexturePath.empty())
				{
					materialData.DiffuseTexturePath = m_directory + materialData.DiffuseTexturePath;
				}

				if (!materialData.NormalTexturePath.empty())
				{
					materialData.NormalTexturePath = m_directory + materialData.NormalTexturePath;
				}

				if (!materialData.EmissiveTexturePath.empty())
				{
					materialData.EmissiveTexturePath = m_directory + materialData.EmissiveTexturePath;
				}

				if (!materialData.MetallicRoughnessTexturePath.empty())
				{
					materialData.MetallicRoughnessTexturePath = m_directory + materialData.MetallicRoughnessTexturePath;
				}

				if (!materialData.AOTexturePath.empty())
				{
					materialData.AOTexturePath = m_directory + materialData.AOTexturePath;
				}

				if (!materialData.DisplacementTexturePath.empty())
				{
					materialData.DisplacementTexturePath = m_directory + materialData.DisplacementTexturePath;
				}

				if (!materialData.MaskTexturePath.empty())
				{
					materialData.MaskTexturePath = m_directory + materialData.MaskTexturePath;
				}
			}
		}
		else if (line.find("v ") == 0)
		{
			ParseLine<glm::vec3>(line, "v %f%f%f", tempVertices);
		}
		else if (line.find("vt ") == 0)
		{
			ParseLine<glm::vec2>(line, "vt %f%f", tempUvs);
		}
		else if (line.find("vn ") == 0)
		{
			ParseLine<glm::vec3>(line, "vn %f%f%f", tempNormals);
		}
		else if (line.find("usemtl ") == 0)
		{
			if (!currentGroup.Indices.empty())
			{
				groups.push_back(currentGroup);
				currentGroup.Indices.clear();
			}

			currentGroup.MaterialName = line.substr(7);
		}
		else if (line.find("f ") == 0)
		{
			ParseIndices(line, currentGroup.Indices);
		}
	}

	if (!currentGroup.Indices.empty())
	{
		groups.push_back(currentGroup);
	}

	if (p_materialsData.empty())
	{
		MaterialData defaultMaterial;
		defaultMaterial.Name = "default";
		p_materialsData.push_back(defaultMaterial);
	}

	struct MeshData
	{
		std::vector<Geometry::Vertex> Vertices;
		std::vector<uint32_t> Indices;
		uint8_t MaterialIndex = 0;
	};

	std::vector<MeshData> results(groups.size());

	const int numVertices = static_cast<int>(tempVertices.size());
	const int numUvs = static_cast<int>(tempUvs.size());
	const int numNormals = static_cast<int>(tempNormals.size());

	for (size_t groupIndex = 0; groupIndex < groups.size(); ++groupIndex)
	{
		const Group& group = groups[groupIndex];

		MeshData data;
		data.Vertices.reserve(group.Indices.size());
		data.Indices.reserve(group.Indices.size());

		std::unordered_map<Geometry::Vertex, uint32_t> vertexMap;
		vertexMap.reserve(group.Indices.size());

		for (const auto& index : group.Indices)
		{
			int posIndex = std::get<0>(index);
			int uvIndex = std::get<1>(index);
			int normIndex = std::get<2>(index);

			if (posIndex < 0)
			{
				posIndex = numVertices + (posIndex + 1);
			}

			if (uvIndex < 0)
			{
				uvIndex = numUvs + (uvIndex + 1);
			}

			if (normIndex < 0)
			{
				normIndex = numNormals + (normIndex + 1);
			}

			Geometry::Vertex vertex{};
			vertex.Position = tempVertices[posIndex];
			vertex.Color = glm::vec4(1.0f);
			vertex.Normal = (normIndex >= 0 && normIndex < numNormals) ? tempNormals[normIndex] : glm::vec3(0.0f, 1.0f, 0.0f);
			vertex.TexCoord = (uvIndex >= 0 && uvIndex < numUvs) ? tempUvs[uvIndex] : glm::vec2(0.0f);

			auto it = vertexMap.find(vertex);

			if (it == vertexMap.end())
			{
				uint32_t newIndex = static_cast<uint32_t>(vertexMap.size());
				vertexMap[vertex] = newIndex;
				data.Vertices.push_back(vertex);
				data.Indices.push_back(newIndex);
			}
			else
			{
				data.Indices.push_back(it->second);
			}
		}

		auto it = std::find_if(p_materialsData.begin(), p_materialsData.end(), [&](const MaterialData& p_materialData)
		{
			return p_materialData.Name == group.MaterialName;
		});

		if (it != p_materialsData.end())
		{
			data.MaterialIndex = static_cast<uint8_t>(std::distance(p_materialsData.begin(), it));
		}
		else
		{
			data.MaterialIndex = 0;
		}

		results[groupIndex] = std::move(data);
	}

	for (auto& data : results)
	{
		std::vector<Geometry::Vertex>& vertices = data.Vertices;
		const std::vector<uint32_t>& indices = data.Indices;

		for (size_t i = 0; i < indices.size(); i += 3)
		{
			uint32_t i0 = indices[i];
			uint32_t i1 = indices[i + 1];
			uint32_t i2 = indices[i + 2];

			Geometry::Vertex& v0 = vertices[i0];
			Geometry::Vertex& v1 = vertices[i1];
			Geometry::Vertex& v2 = vertices[i2];

			glm::vec3 edge1 = v1.Position - v0.Position;
			glm::vec3 edge2 = v2.Position - v0.Position;

			glm::vec2 deltaUV1 = v1.TexCoord - v0.TexCoord;
			glm::vec2 deltaUV2 = v2.TexCoord - v0.TexCoord;

			float denominator = (deltaUV1.x * deltaUV2.y - deltaUV2.x * deltaUV1.y);

			if (std::abs(denominator) > 0.0001f)
			{
				float f = 1.0f / denominator;

				glm::vec3 tangent;
				tangent.x = f * (deltaUV2.y * edge1.x - deltaUV1.y * edge2.x);
				tangent.y = f * (deltaUV2.y * edge1.y - deltaUV1.y * edge2.y);
				tangent.z = f * (deltaUV2.y * edge1.z - deltaUV1.y * edge2.z);

				v0.Tangent += tangent;
				v1.Tangent += tangent;
				v2.Tangent += tangent;
			}
		}

		for (auto& vertex : vertices)
		{
			if (glm::length(vertex.Tangent) > 0.0f)
			{
				vertex.Tangent = glm::normalize(vertex.Tangent);
			}
			else
			{
				if (std::abs(vertex.Normal.y) < 0.999f)
				{
					vertex.Tangent = glm::normalize(glm::cross(vertex.Normal, glm::vec3(0, 1, 0)));
				}
				else
				{
					vertex.Tangent = glm::normalize(glm::cross(vertex.Normal, glm::vec3(1, 0, 0)));
				}
			}
		}

		p_meshes.push_back(new Mesh(data.Vertices, data.Indices, data.MaterialIndex));
	}

	return true;
}

void OnyxRendering::Resources::Parsers::OBJParser::ParseIndices(const std::string_view& p_line, std::vector<std::tuple<uint32_t, uint32_t, uint32_t>>& p_indices)
{
	m_indicesBuffer.clear();

	std::stringstream stream(std::string(p_line.substr(2)));
	std::string token;

	while (stream >> token)
	{
		int positionIndex = -1;
		int texCoordIndex = -1;
		int normalIndex = -1;

		if (sscanf(token.c_str(), "%d/%d/%d", &positionIndex, &texCoordIndex, &normalIndex) == 3)
		{
			positionIndex--;
			texCoordIndex--;
			normalIndex--;
		}
		else if (sscanf(token.c_str(), "%d//%d", &positionIndex, &normalIndex) == 2)
		{
			positionIndex--;
			normalIndex--;
		}
		else if (sscanf(token.c_str(), "%d/%d", &positionIndex, &texCoordIndex) == 2)
		{
			positionIndex--;
			texCoordIndex--;
		}
		else if (sscanf(token.c_str(), "%d", &positionIndex) == 1)
		{
			positionIndex--;
		}

		m_indicesBuffer.emplace_back(positionIndex, texCoordIndex, normalIndex);
	}

	for (size_t i = 1; i + 1 < m_indicesBuffer.size(); ++i)
	{
		p_indices.emplace_back(m_indicesBuffer[0]);
		p_indices.emplace_back(m_indicesBuffer[i]);
		p_indices.emplace_back(m_indicesBuffer[i + 1]);
	}
}
