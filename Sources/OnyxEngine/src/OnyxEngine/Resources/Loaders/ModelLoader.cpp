#include "OnyxEngine/Resources/Loaders/ModelLoader.h"

OnyxEngine::Resources::Parsers::OBJParser OnyxEngine::Resources::Loaders::ModelLoader::s_objParser;

OnyxEngine::Resources::Model* OnyxEngine::Resources::Loaders::ModelLoader::Create(const std::string& p_filePath)
{
	Model* model = new Model(p_filePath);

	if (s_objParser.LoadOBJ(p_filePath, model->m_meshes, model->m_materialData))
	{
		return model;
	}

	delete model;

	return nullptr;
}

void OnyxEngine::Resources::Loaders::ModelLoader::Reload(Model& p_model, const std::string& p_filePath)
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

bool OnyxEngine::Resources::Loaders::ModelLoader::Destroy(Model*& p_model)
{
	if (p_model)
	{
		delete p_model;
		p_model = nullptr;

		return true;
	}

	return false;
}
