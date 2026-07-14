#pragma once

#include <string>
#include <vector>

#include "OnyxRendering/Resources/Parsers/MaterialData.h"

namespace OnyxRendering::Resources
{
	class Mesh;
}

namespace OnyxRendering::Resources::Parsers
{
	class AssimpParser
	{
	public:
		bool LoadModel(const std::string& p_filePath, std::vector<Mesh*>& p_meshes, std::vector<MaterialData>& p_materialsData);
	};
}
