#pragma once

#include <cstdint>
#include <span>

#include "OnyxEngine/Rendering/Settings/EDataType.h"

namespace OnyxEngine::Rendering::Settings
{
	struct VertexAttribute
	{
		EDataType Type = EDataType::FLOAT;
		uint8_t Count = 4;
		bool IsNormalized = false;
	};

	using VertexAttributeLayout = std::span<const VertexAttribute>;
}
