#pragma once

#include <functional>

#include <glm/glm.hpp>

#include "OnyxEngine/Entities/Drawable.h"
#include "OnyxEngine/Rendering/Data/PipelineState.h"
#include "OnyxEngine/Rendering/Driver.h"
#include "OnyxEngine/Rendering/FrameInfo.h"
#include "OnyxEngine/Resources/Mesh.h"
#include "OnyxEngine/Resources/Texture.h"
#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::SceneSystem
{
	class AScene;
}

namespace OnyxEngine::Rendering
{
	class ONYXENGINE_API ARenderer
	{
	public:
		ARenderer(Driver& p_driver);
		virtual ~ARenderer();

		ARenderer(const ARenderer&) = delete;
		ARenderer& operator=(const ARenderer&) = delete;

		void SetViewport(int32_t p_x, int32_t p_y, uint32_t p_width, uint32_t p_height) const;
		virtual void Clear(bool p_colorBuffer, bool p_depthBuffer, bool p_stencilBuffer, const glm::vec4& p_color = glm::vec4(0.0f));

		virtual void BeginFrame(const FrameInfo& p_frameDescriptor);
		virtual void DrawFrame(SceneSystem::AScene* p_scene) = 0;
		virtual void EndFrame();

		virtual void Draw(Data::PipelineState p_pso, const Entities::Drawable& p_drawable);

		void UpdateViewProjectionMatrices(const glm::mat4& p_viewMatrix, const glm::mat4& p_projectionMatrix, const glm::vec3& p_cameraPosition);
		void UpdateTime(float p_time);

		Driver& GetDriver() { return m_driver; }
		const FrameInfo& GetFrameInfo() const { return m_frameDescriptor; }

	protected:
		Driver& m_driver;
		Resources::Texture* m_emptyTexture = nullptr;
		FrameInfo m_frameDescriptor;
	};
}
