#include "OnyxRendering/Features/EngineBufferRenderFeature.h"

#include "OnyxRendering/Core/Renderer.h"
#include "OnyxRendering/Driver.h"
#include "OnyxRendering/Entities/Camera.h"

#if !defined(ONYX_BACKEND_OPENGL)
#include "OnyxRendering/RHI/Software/SWBackend.h"
#endif

OnyxRendering::Features::EngineBufferRenderFeature::EngineBufferRenderFeature(Core::Renderer& p_renderer) :
ARenderFeature(p_renderer, "EngineBuffer")
{
	m_uniformBuffer.Allocate(sizeof(OnyxRendering::Data::EngineUBO));
}

void OnyxRendering::Features::EngineBufferRenderFeature::OnBeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor)
{
	if (p_frameDescriptor.Camera)
	{
		m_engineUBO.View = p_frameDescriptor.Camera->GetViewMatrix();
		m_engineUBO.Projection = p_frameDescriptor.Camera->GetProjectionMatrix();
	}

	m_engineUBO.ViewPos = p_frameDescriptor.CameraPosition;

	if constexpr (Driver::GetBackend() == RHI::EBackendType::OpenGL)
	{
		m_uniformBuffer.Upload(&m_engineUBO);
		m_uniformBuffer.BindIndexed(0);
	}
#if !defined(ONYX_BACKEND_OPENGL)
	else
	{
		if (auto* context = RHI::GetActiveSWContext())
		{
			context->EngineUBO.View = m_engineUBO.View;
			context->EngineUBO.Projection = m_engineUBO.Projection;
			context->EngineUBO.ViewPos = m_engineUBO.ViewPos;
			context->EngineUBO.Time = m_engineUBO.Time;
		}
	}
#endif
}

void OnyxRendering::Features::EngineBufferRenderFeature::OnBeforeDraw(OnyxRendering::Data::PipelineState& p_pipelineState, const OnyxRendering::Entities::Drawable& p_drawable)
{
	if constexpr (Driver::GetBackend() == RHI::EBackendType::OpenGL)
	{
		m_engineUBO.Model = p_drawable.EngineDescriptor.ModelMatrix;
		m_uniformBuffer.Upload(&m_engineUBO);
	}
}
