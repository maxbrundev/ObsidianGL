#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/Common/TRenderbuffer.h"
#include "OnyxRendering/Settings/EInternalFormat.h"

namespace OnyxRendering::RHI
{
	struct SWRenderbufferContext
	{
		uint32_t TargetId = 0;
		uint16_t Width = 0;
		uint16_t Height = 0;
		OnyxRendering::Settings::EInternalFormat Format = OnyxRendering::Settings::EInternalFormat::RGBA8;
	};

	using SWRenderbuffer = TRenderbuffer<EBackendType::ObsidianGL, SWRenderbufferContext>;
}
