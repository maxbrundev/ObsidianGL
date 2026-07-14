#pragma once

#include <functional>

#include <glm/glm.hpp>

#include "OnyxRendering/Entities/Drawable.h"
#include "OnyxRendering/Data/PipelineState.h"
#include "OnyxRendering/Driver.h"
#include "OnyxRendering/Data/FrameDescriptor.h"
#include "OnyxRendering/Resources/Mesh.h"
#include "OnyxRendering/Resources/Texture.h"

namespace OnyxRendering::Core
{
	class ARenderer
	{
	public:
		ARenderer(OnyxRendering::Driver& p_driver);
		virtual ~ARenderer();

		ARenderer(const ARenderer&) = delete;
		ARenderer& operator=(const ARenderer&) = delete;

		void SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height) const;
		virtual void Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer, const glm::vec4& p_color = glm::vec4(0.0f));

		virtual void BeginFrame(const OnyxRendering::Data::FrameDescriptor& p_frameDescriptor);
		virtual void DrawFrame() = 0;
		virtual void EndFrame();

		virtual void Draw(OnyxRendering::Data::PipelineState p_pipelineState, const OnyxRendering::Entities::Drawable& p_drawable);

		OnyxRendering::Driver& GetDriver() { return m_driver; }
		const OnyxRendering::Data::FrameDescriptor& GetFrameDescriptor() const { return m_frameDescriptor; }

	protected:
		OnyxRendering::Driver& m_driver;
		OnyxRendering::Resources::Texture* m_emptyTexture = nullptr;
		OnyxRendering::Data::FrameDescriptor m_frameDescriptor;
	};
}
