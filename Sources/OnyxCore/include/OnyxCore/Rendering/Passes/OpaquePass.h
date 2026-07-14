#pragma once

#include "OnyxRendering/Core/ARenderPass.h"

namespace OnyxCore::Rendering::Passes
{
	class OpaquePass : public OnyxRendering::Core::ARenderPass
	{
	public:
		OpaquePass(OnyxRendering::Core::Renderer& p_renderer);
		~OpaquePass() override = default;

	protected:
		void Draw(OnyxRendering::Data::PipelineState p_pipelineState) override;
	};
}
