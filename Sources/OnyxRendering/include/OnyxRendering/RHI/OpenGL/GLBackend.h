#pragma once

#include "OnyxRendering/RHI/Common/TBackend.h"

namespace OnyxRendering::RHI
{
	struct GLBackendContext {};

	using GLBackend = TBackend<EBackendType::OpenGL, GLBackendContext>;
}
