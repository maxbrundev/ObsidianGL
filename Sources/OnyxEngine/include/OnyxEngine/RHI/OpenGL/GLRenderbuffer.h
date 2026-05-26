#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TRenderbuffer.h"
#include "OnyxEngine/Rendering/Settings/EInternalFormat.h"

namespace OnyxEngine::RHI
{
	struct GLRenderbufferContext
	{
		uint32_t ID = 0;
		uint16_t Width = 0;
		uint16_t Height = 0;
		bool IsAllocated = false;
		Rendering::Settings::EInternalFormat Format = Rendering::Settings::EInternalFormat::RGBA8;
	};

	using GLRenderbuffer = TRenderbuffer<EBackendType::OpenGL, GLRenderbufferContext>;
}
