#include "OnyxRendering/Core/Renderer.h"


#include "OnyxRendering/Core/ARenderPass.h"
#include "OnyxRendering/Features/ARenderFeature.h"

OnyxRendering::Core::Renderer::Renderer(OnyxRendering::Driver& p_driver) :
ARenderer(p_driver)
{
}

void OnyxRendering::Core::Renderer::BeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor)
{

	ARenderer::BeginFrame(p_frameDescriptor);

	for (const auto& [typeID, feature] : m_features)
	{
		feature->OnBeginFrame(p_frameDescriptor);
	}

	for (const auto& [order, pass] : m_passes)
	{
		if (pass.second->IsEnabled())
		{
			pass.second->OnBeginFrame(p_frameDescriptor);
		}
	}
}

void OnyxRendering::Core::Renderer::DrawFrame()
{

	OnyxRendering::Data::PipelineState defaultState = m_driver.CreatePipelineState();

	for (const auto& [order, pass] : m_passes)
	{

		SetViewport(0, 0, m_frameDescriptor.Width, m_frameDescriptor.Height);

		if (pass.second->IsEnabled())
		{
			pass.second->Draw(defaultState);
		}
	}
}

void OnyxRendering::Core::Renderer::EndFrame()
{

	for (const auto& [order, pass] : m_passes)
	{
		if (pass.second->IsEnabled())
		{
			pass.second->OnEndFrame();
		}
	}

	for (const auto& [typeID, feature] : m_features)
	{
		feature->OnEndFrame();
	}

	ARenderer::EndFrame();
}

void OnyxRendering::Core::Renderer::Draw(OnyxRendering::Data::PipelineState p_pipelineState, const OnyxRendering::Entities::Drawable& p_drawable)
{
	for (const auto& [typeID, feature] : m_features)
	{
		feature->OnBeforeDraw(p_pipelineState, p_drawable);
	}

	ARenderer::Draw(p_pipelineState, p_drawable);

	for (const auto& [typeID, feature] : m_features)
	{
		feature->OnAfterDraw(p_drawable);
	}
}
