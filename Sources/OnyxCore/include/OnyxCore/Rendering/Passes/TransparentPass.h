#pragma once

#include "OnyxRendering/Core/ARenderPass.h"

namespace OnyxCore::Rendering::Passes
{
	class TransparentPass : public OnyxRendering::Core::ARenderPass
	{
	public:
		TransparentPass(OnyxRendering::Core::Renderer& p_renderer);
		~TransparentPass() override = default;

	protected:
		void Draw(OnyxRendering::Data::PipelineState p_pipelineState) override;
	};
}
