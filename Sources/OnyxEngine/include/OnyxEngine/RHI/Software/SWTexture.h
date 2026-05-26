#pragma once

#include <string>

#include "OnyxEngine/RHI/Common/TTexture.h"
#include "OnyxEngine/RHI/Software/SWTextureHandle.h"
#include "OnyxEngine/Rendering/Settings/TextureDescriptor.h"

namespace OnyxEngine::RHI
{
	struct SWTextureContext
	{
		Rendering::Settings::TextureDescriptor Descriptor;
		bool IsAllocated = false;
		std::string DebugName;
	};

	using SWTexture = TTexture<EBackendType::ObsidianGL, SWTextureContext, SWTextureHandleContext>;
}
