#pragma once

#include <cstdint>
#include <span>

#include "OnyxRendering/Settings/EDataType.h"

namespace OnyxRendering::Settings
{
	struct VertexAttribute
	{
		EDataType Type = EDataType::FLOAT;
		uint8_t Count = 4;
		bool IsNormalized = false;
	};

	using VertexAttributeLayout = std::span<const VertexAttribute>;
}
