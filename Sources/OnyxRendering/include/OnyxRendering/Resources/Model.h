#pragma once

#include <string>
#include <vector>

#include "OnyxRendering/Resources/Mesh.h"
#include "OnyxRendering/Resources/Parsers/MaterialData.h"

namespace OnyxRendering::Resources::Loaders
{
	class ModelLoader;
}

namespace OnyxRendering::Resources
{
	class Model
	{
		friend class Loaders::ModelLoader;

	public:
		Model(const std::string& p_filePath);
		Model(std::vector<Mesh*> p_meshes);
		~Model();

		const std::vector<Mesh*>& GetMeshes() const;
		const std::vector<Parsers::MaterialData>& GetMaterialData() const;
		const std::string& GetPath() const;

	private:
		std::string m_path;
		std::vector<Mesh*> m_meshes;
		std::vector<Parsers::MaterialData> m_materialData;
	};
}
