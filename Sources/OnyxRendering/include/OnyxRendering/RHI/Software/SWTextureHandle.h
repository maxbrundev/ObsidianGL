#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/Common/TTextureHandle.h"

namespace OnyxRendering::RHI
{
	struct SWTextureHandleContext
	{
		uint32_t PoolID = 0;
		OnyxRendering::Settings::ETextureType Type = OnyxRendering::Settings::ETextureType::TEXTURE_2D;
	};

	using SWTextureHandle = TTextureHandle<EBackendType::ObsidianGL, SWTextureHandleContext>;
}
