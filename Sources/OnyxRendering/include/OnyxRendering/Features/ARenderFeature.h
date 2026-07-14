#pragma once

#include <string>

#include "OnyxRendering/Entities/Drawable.h"
#include "OnyxRendering/Data/PipelineState.h"
#include "OnyxRendering/Data/FrameDescriptor.h"

namespace OnyxRendering::Core
{
	class Renderer;
}

namespace OnyxRendering::Features
{
	class ARenderFeature
	{
	public:
		virtual ~ARenderFeature() = default;

		const std::string Name;

	protected:
		ARenderFeature(Core::Renderer& p_renderer, std::string p_name = "");

		virtual void OnBeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor) {}
		virtual void OnEndFrame() {}
		virtual void OnBeforeDraw(OnyxRendering::Data::PipelineState& p_pipelineState, const OnyxRendering::Entities::Drawable& p_drawable) {}
		virtual void OnAfterDraw(const OnyxRendering::Entities::Drawable& p_drawable) {}

	protected:
		Core::Renderer& m_renderer;

	private:
		friend class Core::Renderer;
	};
}
