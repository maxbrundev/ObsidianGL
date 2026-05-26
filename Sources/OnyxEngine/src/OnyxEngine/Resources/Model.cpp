#include "OnyxEngine/Resources/Model.h"

OnyxEngine::Resources::Model::Model(const std::string& p_filePath) :
	m_path(p_filePath)
{
}

OnyxEngine::Resources::Model::~Model()
{
	for (auto& mesh : m_meshes)
	{
		delete mesh;
		mesh = nullptr;
	}
}

const std::vector<OnyxEngine::Resources::Mesh*>& OnyxEngine::Resources::Model::GetMeshes() const
{
	return m_meshes;
}

const std::vector<OnyxEngine::Resources::Parsers::MaterialData>& OnyxEngine::Resources::Model::GetMaterialData() const
{
	return m_materialData;
}

const std::string& OnyxEngine::Resources::Model::GetPath() const
{
	return m_path;
}
