#include "OnyxEngine/Rendering/Passes/TransparentPass.h"

#include "OnyxEngine/Rendering/SceneRenderer.h"

OnyxEngine::Rendering::Passes::TransparentPass::TransparentPass(Renderer& p_renderer) :
ARenderPass(p_renderer)
{
}

void OnyxEngine::Rendering::Passes::TransparentPass::OnBeginFrame(const FrameInfo&)
{
}

void OnyxEngine::Rendering::Passes::TransparentPass::OnEndFrame()
{
}

void OnyxEngine::Rendering::Passes::TransparentPass::Draw(Data::PipelineState p_pso, SceneSystem::AScene*)
{
	auto& sceneRenderer = static_cast<SceneRenderer&>(m_renderer);

	for (const auto& [distanceToCamera, drawable] : sceneRenderer.GetSceneDrawables().Transparents)
	{
		m_renderer.Draw(p_pso, drawable);
	}
}
