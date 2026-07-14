#pragma once

#include <cstdint>

#include "OnyxRendering/RHI/Common/TVertexArray.h"
#include "OnyxRendering/RHI/OpenGL/GLVertexBuffer.h"
#include "OnyxRendering/RHI/OpenGL/GLIndexBuffer.h"

namespace OnyxRendering::RHI
{
	struct GLVertexArrayContext
	{
		uint32_t ID = 0;
		uint32_t AttributeCount = 0;
	};

	using GLVertexArray = TVertexArray<EBackendType::OpenGL, GLVertexArrayContext, GLVertexBufferContext, GLIndexBufferContext, GLBufferContext>;
}
