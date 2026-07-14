#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>

#include "OnyxRendering/RHI/Common/TFramebuffer.h"
#include "OnyxRendering/RHI/OpenGL/GLTexture.h"
#include "OnyxRendering/RHI/OpenGL/GLRenderbuffer.h"

namespace OnyxRendering::RHI
{
	struct GLFramebufferContext
	{
		uint32_t ID = 0;
		bool IsValidated = false;
		std::string DebugName;

		std::unordered_map<uint32_t, TFramebufferAttachment<EBackendType::OpenGL, GLTextureContext, GLTextureHandleContext, GLRenderbufferContext>> Attachments;
	};

	using GLFramebuffer = TFramebuffer<EBackendType::OpenGL, GLFramebufferContext, GLTextureContext, GLTextureHandleContext, GLRenderbufferContext>;
}
