#pragma once

#include <string>
#include <vector>

#include "OnyxRendering/Resources/Parsers/MaterialData.h"

namespace OnyxRendering::Resources::Parsers
{
	class MTLParser
	{
	public:
		static std::vector<MaterialData> Parse(const std::string& p_filePath);
	};
}
