#pragma once

#include "OnyxRendering/Data/PipelineState.h"

namespace OnyxRendering::Settings
{
	struct DriverSettings
	{
		bool DebugMode = false;

		OnyxRendering::Data::PipelineState DefaultPipelineState{};
	};
}
