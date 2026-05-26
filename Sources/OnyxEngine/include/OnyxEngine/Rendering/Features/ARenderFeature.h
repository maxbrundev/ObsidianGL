#pragma once

#include <string>

#include "OnyxEngine/Entities/Drawable.h"
#include "OnyxEngine/Rendering/Data/PipelineState.h"
#include "OnyxEngine/Rendering/FrameInfo.h"

namespace OnyxEngine::Rendering
{
	class Renderer;
}

namespace OnyxEngine::Rendering::Features
{
	class ARenderFeature
	{
	public:
		ARenderFeature(Renderer& p_renderer, std::string p_name = "");
		virtual ~ARenderFeature() = default;

		virtual void OnBeginFrame(const FrameInfo& p_frameDescriptor) = 0;
		virtual void OnEndFrame() = 0;
		virtual void OnBeforeDraw(Data::PipelineState& p_pso, const Entities::Drawable& p_drawable) = 0;
		virtual void OnAfterDraw(const Entities::Drawable& p_drawable) = 0;

		void SetEnabled(bool p_value);
		bool IsEnabled() const;

	public:
		const std::string Name;

	protected:
		Renderer& m_renderer;
		bool m_isEnabled = true;
	};
}
