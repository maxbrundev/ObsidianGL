#pragma once

#include <string>
#include <vector>

#include "OnyxEngine/Resources/Mesh.h"
#include "OnyxEngine/Resources/Parsers/MaterialData.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Resources::Loaders
{
	class ModelLoader;
}

namespace OnyxEngine::Resources
{
	class ONYXENGINE_API Model
	{
		friend class Loaders::ModelLoader;

	public:
		Model(const std::string& p_filePath);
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
