#pragma once

#include "OnyxEngine/Rendering/Passes/ARenderPass.h"

namespace OnyxEngine::Rendering::Passes
{
	class OpaquePass : public ARenderPass
	{
	public:
		OpaquePass(Renderer& p_renderer);
		~OpaquePass() override = default;

		void OnBeginFrame(const FrameInfo& p_frameDescriptor) override;
		void OnEndFrame() override;
		void Draw(Data::PipelineState p_pso, SceneSystem::AScene* p_scene) override;
	};
}
