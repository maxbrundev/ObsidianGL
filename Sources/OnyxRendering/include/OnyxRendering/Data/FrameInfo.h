#pragma once

#include <cstdint>

namespace OnyxRendering::Data
{
	struct FrameInfo
	{
		uint64_t BatchCount = 0;
		uint64_t InstanceCount = 0;
		uint64_t PolyCount = 0;
		uint64_t VertexCount = 0;
	};
}
