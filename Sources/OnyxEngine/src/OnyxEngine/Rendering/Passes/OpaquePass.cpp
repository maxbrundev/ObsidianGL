#include "OnyxEngine/Rendering/Passes/OpaquePass.h"

#include "OnyxEngine/Rendering/SceneRenderer.h"

OnyxEngine::Rendering::Passes::OpaquePass::OpaquePass(Renderer& p_renderer) :
ARenderPass(p_renderer)
{
}

void OnyxEngine::Rendering::Passes::OpaquePass::OnBeginFrame(const FrameInfo&)
{
}

void OnyxEngine::Rendering::Passes::OpaquePass::OnEndFrame()
{
}

void OnyxEngine::Rendering::Passes::OpaquePass::Draw(Data::PipelineState p_pso, SceneSystem::AScene*)
{
	auto& sceneRenderer = static_cast<SceneRenderer&>(m_renderer);

	for (const auto& [distanceToCamera, drawable] : sceneRenderer.GetSceneDrawables().Opaques)
	{
		m_renderer.Draw(p_pso, drawable);
	}
}
