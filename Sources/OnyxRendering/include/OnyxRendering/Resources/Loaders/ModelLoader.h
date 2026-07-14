#pragma once

#include <string>

#include "OnyxRendering/Resources/Model.h"
#include "OnyxRendering/Resources/Parsers/OBJParser.h"
#include "OnyxRendering/Resources/Parsers/AssimpParser.h"

namespace OnyxRendering::Resources::Loaders
{
	class ModelLoader
	{
	public:
		ModelLoader() = delete;

		static Model* Create(const std::string& p_filePath);
		static void Reload(Model& p_model, const std::string& p_filePath);
		static bool Destroy(Model*& p_model);

	private:
		static Parsers::OBJParser s_objParser;
		static Parsers::AssimpParser s_assimpParser;
	};
}
