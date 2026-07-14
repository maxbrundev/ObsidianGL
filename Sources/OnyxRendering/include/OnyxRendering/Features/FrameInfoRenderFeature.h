#pragma once

#include <cstdint>

#include "OnyxRendering/Features/ARenderFeature.h"
#include "OnyxRendering/Data/FrameInfo.h"

namespace OnyxRendering::Features
{
	class FrameInfoRenderFeature : public ARenderFeature
	{
	public:
		FrameInfoRenderFeature(Core::Renderer& p_renderer);
		~FrameInfoRenderFeature() override = default;

		const OnyxRendering::Data::FrameInfo& GetFrameInfo() const;

	protected:
		void OnBeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor) override;
		void OnEndFrame() override;
		void OnAfterDraw(const OnyxRendering::Entities::Drawable& p_drawable) override;

	private:
		bool m_isFrameInfoDataValid;
		OnyxRendering::Data::FrameInfo m_frameInfo;
	};
}
