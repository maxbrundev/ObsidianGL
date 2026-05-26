#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TTextureHandle.h"

namespace OnyxEngine::RHI
{
	struct GLTextureHandleContext
	{
		uint32_t ID = 0;
		const uint32_t Type;
	};

	using GLTextureHandle = TTextureHandle<EBackendType::OpenGL, GLTextureHandleContext>;
}
