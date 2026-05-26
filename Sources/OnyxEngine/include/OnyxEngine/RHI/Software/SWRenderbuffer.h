#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TRenderbuffer.h"
#include "OnyxEngine/Rendering/Settings/EInternalFormat.h"

namespace OnyxEngine::RHI
{
	struct SWRenderbufferContext
	{
		uint32_t TargetId = 0;
		uint16_t Width = 0;
		uint16_t Height = 0;
		Rendering::Settings::EInternalFormat Format = Rendering::Settings::EInternalFormat::RGBA8;
	};

	using SWRenderbuffer = TRenderbuffer<EBackendType::ObsidianGL, SWRenderbufferContext>;
}
