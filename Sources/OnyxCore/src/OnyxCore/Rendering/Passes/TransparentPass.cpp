#include "OnyxCore/Rendering/Passes/TransparentPass.h"

#include "OnyxCore/Rendering/SceneRenderer.h"

OnyxCore::Rendering::Passes::TransparentPass::TransparentPass(OnyxRendering::Core::Renderer& p_renderer) :
OnyxRendering::Core::ARenderPass(p_renderer)
{
}

void OnyxCore::Rendering::Passes::TransparentPass::Draw(OnyxRendering::Data::PipelineState p_pipelineState)
{
	auto& sceneRenderer = static_cast<SceneRenderer&>(m_renderer);

	for (const auto& [drawOrder, drawable] : sceneRenderer.GetSceneDrawables().Transparents)
	{
		m_renderer.Draw(p_pipelineState, drawable);
	}
}
