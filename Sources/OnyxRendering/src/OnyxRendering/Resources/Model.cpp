#include "OnyxRendering/Resources/Model.h"

#include <utility>

OnyxRendering::Resources::Model::Model(const std::string& p_filePath) :
	m_path(p_filePath)
{
}

OnyxRendering::Resources::Model::Model(std::vector<Mesh*> p_meshes) :
	m_meshes(std::move(p_meshes))
{
}

OnyxRendering::Resources::Model::~Model()
{
	for (auto& mesh : m_meshes)
	{
		delete mesh;
		mesh = nullptr;
	}
}

const std::vector<OnyxRendering::Resources::Mesh*>& OnyxRendering::Resources::Model::GetMeshes() const
{
	return m_meshes;
}

const std::vector<OnyxRendering::Resources::Parsers::MaterialData>& OnyxRendering::Resources::Model::GetMaterialData() const
{
	return m_materialData;
}

const std::string& OnyxRendering::Resources::Model::GetPath() const
{
	return m_path;
}
