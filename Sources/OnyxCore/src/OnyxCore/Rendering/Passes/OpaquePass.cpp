#include "OnyxCore/Rendering/Passes/OpaquePass.h"

#include "OnyxCore/Rendering/SceneRenderer.h"

OnyxCore::Rendering::Passes::OpaquePass::OpaquePass(OnyxRendering::Core::Renderer& p_renderer) :
OnyxRendering::Core::ARenderPass(p_renderer)
{
}

void OnyxCore::Rendering::Passes::OpaquePass::Draw(OnyxRendering::Data::PipelineState p_pipelineState)
{
	auto& sceneRenderer = static_cast<SceneRenderer&>(m_renderer);

	for (const auto& [drawOrder, drawable] : sceneRenderer.GetSceneDrawables().Opaques)
	{
		m_renderer.Draw(p_pipelineState, drawable);
	}
}
