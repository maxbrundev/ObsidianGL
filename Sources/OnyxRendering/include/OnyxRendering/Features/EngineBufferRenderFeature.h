#pragma once

#include <glm/glm.hpp>

#include "OnyxRendering/Features/ARenderFeature.h"
#include "OnyxRendering/RHI/UniformBuffer.h"
#include "OnyxRendering/Data/EngineUBO.h"

namespace OnyxRendering::Features
{
	class EngineBufferRenderFeature : public ARenderFeature
	{
	public:
		EngineBufferRenderFeature(Core::Renderer& p_renderer);

	protected:
		void OnBeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor) override;
		void OnBeforeDraw(OnyxRendering::Data::PipelineState& p_pipelineState, const OnyxRendering::Entities::Drawable& p_drawable) override;

	private:
		OnyxRendering::Data::EngineUBO m_engineUBO;
		RHI::UniformBuffer m_uniformBuffer;
	};
}
