#pragma once

#include <OnyxRendering/Data/PipelineState.h>
#include <OnyxRendering/Core/ARenderPass.h>

#include "Game/Rendering/WorldRenderContext.h"

namespace Game::Rendering
{
	class WorldTransparentPass : public OnyxRendering::Core::ARenderPass
	{
	public:
		WorldTransparentPass(OnyxRendering::Core::Renderer& p_renderer, WorldRenderContext& p_context);
		~WorldTransparentPass() override = default;

	protected:
		void Draw(OnyxRendering::Data::PipelineState p_pipelineState) override;

	private:
		WorldRenderContext& m_context;
		OnyxRendering::Data::PipelineState m_waterState;
	};
}
