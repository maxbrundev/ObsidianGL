#pragma once

#include <string>
#include <vector>

#include "OnyxEngine/Resources/Parsers/MaterialData.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Resources::Parsers
{
	class ONYXENGINE_API MTLParser
	{
	public:
		static std::vector<MaterialData> Parse(const std::string& p_filePath);
	};
}
