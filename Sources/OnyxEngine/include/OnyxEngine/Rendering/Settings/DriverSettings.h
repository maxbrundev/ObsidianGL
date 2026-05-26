#pragma once

#include "OnyxEngine/Rendering/Data/PipelineState.h"

namespace OnyxEngine::Rendering::Settings
{
	struct DriverSettings
	{
		bool DebugMode = false;

		OnyxEngine::Rendering::Data::PipelineState DefaultPipelineState{};
	};
}
