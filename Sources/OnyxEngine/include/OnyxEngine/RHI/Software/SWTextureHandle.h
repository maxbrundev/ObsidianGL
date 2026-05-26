#pragma once

#include <cstdint>

#include "OnyxEngine/RHI/Common/TTextureHandle.h"

namespace OnyxEngine::RHI
{
	struct SWTextureHandleContext
	{
		uint32_t PoolID = 0;
		Rendering::Settings::ETextureType Type = Rendering::Settings::ETextureType::TEXTURE_2D;
	};

	using SWTextureHandle = TTextureHandle<EBackendType::ObsidianGL, SWTextureHandleContext>;
}
