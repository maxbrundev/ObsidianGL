#pragma once

#include <string>

#include "OnyxEngine/Resources/Model.h"
#include "OnyxEngine/Resources/Parsers/OBJParser.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Resources::Loaders
{
	class ONYXENGINE_API ModelLoader
	{
	public:
		ModelLoader() = delete;

		static Model* Create(const std::string& p_filePath);
		static void Reload(Model& p_model, const std::string& p_filePath);
		static bool Destroy(Model*& p_model);

	private:
		static Parsers::OBJParser s_objParser;
	};
}
