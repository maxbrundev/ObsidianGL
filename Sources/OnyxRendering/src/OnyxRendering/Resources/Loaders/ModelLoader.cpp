#include "OnyxRendering/Resources/Loaders/ModelLoader.h"

OnyxRendering::Resources::Parsers::OBJParser OnyxRendering::Resources::Loaders::ModelLoader::s_objParser;
OnyxRendering::Resources::Parsers::AssimpParser OnyxRendering::Resources::Loaders::ModelLoader::s_assimpParser;

OnyxRendering::Resources::Model* OnyxRendering::Resources::Loaders::ModelLoader::Create(const std::string& p_filePath)
{
	Model* model = new Model(p_filePath);

	bool loaded = false;

	if (p_filePath.size() >= 4 && p_filePath.compare(p_filePath.size() - 4, 4, ".obj") == 0)
	{
		loaded = s_objParser.LoadOBJ(p_filePath, model->m_meshes, model->m_materialData);
	}
	else
	{
		loaded = s_assimpParser.LoadModel(p_filePath, model->m_meshes, model->m_materialData);
	}

	if (loaded)
	{
		return model;
	}

	delete model;

	return nullptr;
}

void OnyxRendering::Resources::Loaders::ModelLoader::Reload(Model& p_model, const std::string& p_filePath)
{
	Model* newModel = Create(p_filePath);

	if (newModel)
	{
		p_model.m_meshes = newModel->m_meshes;
		p_model.m_materialData = newModel->m_materialData;
		newModel->m_meshes.clear();

		delete newModel;
	}
}

bool OnyxRendering::Resources::Loaders::ModelLoader::Destroy(Model*& p_model)
{
	if (p_model)
	{
		delete p_model;
		p_model = nullptr;

		return true;
	}

	return false;
}
