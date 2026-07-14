#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>

#include "OnyxRendering/RHI/Common/TFramebuffer.h"
#include "OnyxRendering/RHI/Software/SWTexture.h"
#include "OnyxRendering/RHI/Software/SWRenderbuffer.h"

namespace OnyxRendering::RHI
{
	struct SWFramebufferContext
	{
		uint32_t TargetID = 0;
		bool IsValidated = false;
		std::string DebugName;

		std::unordered_map<uint32_t, TFramebufferAttachment<EBackendType::ObsidianGL, SWTextureContext, SWTextureHandleContext, SWRenderbufferContext>> Attachments;
	};

	using SWFramebuffer = TFramebuffer<EBackendType::ObsidianGL, SWFramebufferContext, SWTextureContext, SWTextureHandleContext, SWRenderbufferContext>;
}
