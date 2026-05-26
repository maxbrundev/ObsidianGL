#pragma once

#include <string>

#include "OnyxEngine/Rendering/Data/PipelineState.h"
#include "OnyxEngine/Rendering/FrameInfo.h"
#include "OnyxEngine/Rendering/PassOrder.h"

namespace OnyxEngine::SceneSystem
{
	class AScene;
}

namespace OnyxEngine::Rendering
{
	class Renderer;
}

namespace OnyxEngine::Rendering::Passes
{
	class ARenderPass
	{
	public:
		ARenderPass(Renderer& p_renderer);
		virtual ~ARenderPass() = default;

		virtual void OnBeginFrame(const FrameInfo& p_frameDescriptor) = 0;
		virtual void OnEndFrame() = 0;
		virtual void Draw(Data::PipelineState p_pso, SceneSystem::AScene* p_scene) = 0;

		void SetEnabled(bool p_value);
		bool IsEnabled() const;

	protected:
		Renderer& m_renderer;
		bool m_isEnabled = true;
	};
}
