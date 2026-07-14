#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/Common/TRenderbuffer.h"
#include "OnyxRendering/Settings/EInternalFormat.h"

namespace OnyxRendering::RHI
{
	struct GLRenderbufferContext
	{
		uint32_t ID = 0;
		uint16_t Width = 0;
		uint16_t Height = 0;
		bool IsAllocated = false;
		OnyxRendering::Settings::EInternalFormat Format = OnyxRendering::Settings::EInternalFormat::RGBA8;
	};

	using GLRenderbuffer = TRenderbuffer<EBackendType::OpenGL, GLRenderbufferContext>;
}
