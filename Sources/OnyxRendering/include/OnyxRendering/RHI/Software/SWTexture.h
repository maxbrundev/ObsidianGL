#pragma once

#include <string>

#include "OnyxRendering/RHI/Common/TTexture.h"
#include "OnyxRendering/RHI/Software/SWTextureHandle.h"
#include "OnyxRendering/Settings/TextureDescriptor.h"

namespace OnyxRendering::RHI
{
	struct SWTextureContext
	{
		OnyxRendering::Settings::TextureDescriptor Descriptor;
		bool IsAllocated = false;
		std::string DebugName;
	};

	using SWTexture = TTexture<EBackendType::ObsidianGL, SWTextureContext, SWTextureHandleContext>;
}
