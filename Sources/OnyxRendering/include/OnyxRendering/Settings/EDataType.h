#pragma once

#include <cstdint>

namespace OnyxRendering::Settings
{
	enum class EDataType : uint8_t
	{
		BYTE,
		UNSIGNED_BYTE,
		SHORT,
		UNSIGNED_SHORT,
		INT,
		UNSIGNED_INT,
		FLOAT,
		DOUBLE
	};
}
