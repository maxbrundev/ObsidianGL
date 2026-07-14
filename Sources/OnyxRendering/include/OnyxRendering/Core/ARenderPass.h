#pragma once

#include <string>

#include "OnyxRendering/Data/PipelineState.h"
#include "OnyxRendering/Data/FrameDescriptor.h"
#include "OnyxRendering/Settings/PassOrder.h"

namespace OnyxRendering::Core
{
	class Renderer;
}

namespace OnyxRendering::Core
{
	class ARenderPass
	{
	public:
		ARenderPass(Renderer& p_renderer);
		virtual ~ARenderPass() = default;

		void SetEnabled(bool p_value);
		bool IsEnabled() const;

	protected:
		virtual void OnBeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor) {}
		virtual void OnEndFrame() {}
		virtual void Draw(OnyxRendering::Data::PipelineState p_pipelineState) = 0;

	protected:
		Renderer& m_renderer;
		bool m_isEnabled = true;

		friend class Renderer;
	};
}
