#pragma once

#include <cstdint>

namespace OnyxEngine::Rendering::Settings
{
	enum class ERenderingCapability : uint8_t
	{
		ALPHA_TEST,
		BLEND,
		CULL_FACE,
		DEPTH_TEST,
		DITHER,
		MULTISAMPLE,
		POLYGON_OFFSET_FILL,
		SAMPLE_ALPHA_TO_COVERAGE,
		SAMPLE_COVERAGE,
		SCISSOR_TEST,
		STENCIL_TEST
	};
}
