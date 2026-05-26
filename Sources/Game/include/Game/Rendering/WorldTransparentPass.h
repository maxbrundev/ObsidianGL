#pragma once

#include <OnyxEngine/Rendering/Data/PipelineState.h>
#include <OnyxEngine/Rendering/Passes/ARenderPass.h>

#include "Game/Rendering/WorldRenderContext.h"

namespace Game::Rendering
{
	class WorldTransparentPass : public OnyxEngine::Rendering::Passes::ARenderPass
	{
	public:
		WorldTransparentPass(OnyxEngine::Rendering::Renderer& p_renderer, WorldRenderContext& p_context);
		~WorldTransparentPass() override = default;

		void OnBeginFrame(const OnyxEngine::Rendering::FrameInfo&) override {}
		void OnEndFrame() override {}
		void Draw(OnyxEngine::Rendering::Data::PipelineState p_pso, OnyxEngine::SceneSystem::AScene* p_scene) override;

	private:
		WorldRenderContext& m_context;
		OnyxEngine::Rendering::Data::PipelineState m_waterState;
	};
}
