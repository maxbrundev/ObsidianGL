#include "OnyxRendering/Resources/Parsers/AssimpParser.h"

#include <initializer_list>

#include <glm/glm.hpp>

#include <assimp/Importer.hpp>
#include <assimp/scene.h>
#include <assimp/postprocess.h>

#include "OnyxRendering/Resources/Mesh.h"
#include "OnyxRendering/Geometry/Vertex.h"

namespace
{
	std::string ExtractDirectory(const std::string& p_filePath)
	{
		size_t lastSlash = p_filePath.find_last_of("/\\");

		if (lastSlash == std::string::npos)
		{
			return "";
		}

		return p_filePath.substr(0, lastSlash + 1);
	}

	std::string FindTexture(const aiMaterial* p_material, const std::string& p_directory, std::initializer_list<aiTextureType> p_types)
	{
		for (aiTextureType type : p_types)
		{
			if (p_material->GetTextureCount(type) > 0)
			{
				aiString path;

				if (p_material->GetTexture(type, 0, &path) == AI_SUCCESS)
				{
					std::string result = path.C_Str();

					for (auto& character : result)
					{
						if (character == '\\')
						{
							character = '/';
						}
					}

					return p_directory + result;
				}
			}
		}

		return "";
	}
}

bool OnyxRendering::Resources::Parsers::AssimpParser::LoadModel(const std::string& p_filePath, std::vector<Mesh*>& p_meshes, std::vector<MaterialData>& p_materialsData)
{
	Assimp::Importer importer;

	const aiScene* scene = importer.ReadFile(p_filePath,
		aiProcess_Triangulate | aiProcess_GenSmoothNormals | aiProcess_CalcTangentSpace | aiProcess_JoinIdenticalVertices | aiProcess_PreTransformVertices);

	if (!scene || (scene->mFlags & AI_SCENE_FLAGS_INCOMPLETE) || !scene->mRootNode)
	{
		return false;
	}

	const std::string directory = ExtractDirectory(p_filePath);

	for (unsigned int materialIndex = 0; materialIndex < scene->mNumMaterials; ++materialIndex)
	{
		const aiMaterial* material = scene->mMaterials[materialIndex];

		MaterialData data;

		aiString name;

		if (material->Get(AI_MATKEY_NAME, name) == AI_SUCCESS)
		{
			data.Name = name.C_Str();
		}

		data.DiffuseTexturePath = FindTexture(material, directory, { aiTextureType_DIFFUSE, aiTextureType_BASE_COLOR });
		data.NormalTexturePath = FindTexture(material, directory, { aiTextureType_NORMALS, aiTextureType_HEIGHT });
		data.MetallicRoughnessTexturePath = FindTexture(material, directory, { aiTextureType_METALNESS, aiTextureType_DIFFUSE_ROUGHNESS, aiTextureType_UNKNOWN });
		data.EmissiveTexturePath = FindTexture(material, directory, { aiTextureType_EMISSIVE, aiTextureType_EMISSION_COLOR });
		data.AOTexturePath = FindTexture(material, directory, { aiTextureType_AMBIENT_OCCLUSION, aiTextureType_LIGHTMAP });
		data.DisplacementTexturePath = FindTexture(material, directory, { aiTextureType_DISPLACEMENT });
		data.MaskTexturePath = FindTexture(material, directory, { aiTextureType_OPACITY });

		aiColor3D diffuseColor(1.0f, 1.0f, 1.0f);
		material->Get(AI_MATKEY_COLOR_DIFFUSE, diffuseColor);
		data.DiffuseColor = glm::vec3(diffuseColor.r, diffuseColor.g, diffuseColor.b);

		p_materialsData.push_back(data);
	}

	for (unsigned int meshIndex = 0; meshIndex < scene->mNumMeshes; ++meshIndex)
	{
		const aiMesh* mesh = scene->mMeshes[meshIndex];

		std::vector<Geometry::Vertex> vertices;
		vertices.reserve(mesh->mNumVertices);

		for (unsigned int i = 0; i < mesh->mNumVertices; ++i)
		{
			Geometry::Vertex vertex{};

			vertex.Position = glm::vec3(mesh->mVertices[i].x, mesh->mVertices[i].y, mesh->mVertices[i].z);
			vertex.Color = glm::vec4(1.0f);
			vertex.Normal = mesh->HasNormals() ? glm::vec3(mesh->mNormals[i].x, mesh->mNormals[i].y, mesh->mNormals[i].z) : glm::vec3(0.0f, 1.0f, 0.0f);
			vertex.TexCoord = mesh->HasTextureCoords(0) ? glm::vec2(mesh->mTextureCoords[0][i].x, mesh->mTextureCoords[0][i].y) : glm::vec2(0.0f);
			vertex.Tangent = mesh->HasTangentsAndBitangents() ? glm::vec3(mesh->mTangents[i].x, mesh->mTangents[i].y, mesh->mTangents[i].z) : glm::vec3(0.0f);

			vertices.push_back(vertex);
		}

		std::vector<uint32_t> indices;
		indices.reserve(mesh->mNumFaces * 3);

		for (unsigned int faceIndex = 0; faceIndex < mesh->mNumFaces; ++faceIndex)
		{
			const aiFace& face = mesh->mFaces[faceIndex];

			for (unsigned int j = 0; j < face.mNumIndices; ++j)
			{
				indices.push_back(face.mIndices[j]);
			}
		}

		p_meshes.push_back(new Mesh(vertices, indices, mesh->mMaterialIndex));
	}

	return true;
}
