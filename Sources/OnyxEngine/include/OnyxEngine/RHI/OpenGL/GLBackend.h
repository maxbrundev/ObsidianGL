#pragma once

#include "OnyxEngine/RHI/Common/TBackend.h"

namespace OnyxEngine::RHI
{
	struct GLBackendContext {};

	using GLBackend = TBackend<EBackendType::OpenGL, GLBackendContext>;
}
