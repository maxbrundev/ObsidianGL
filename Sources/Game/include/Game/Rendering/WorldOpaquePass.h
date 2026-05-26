#pragma once

#include <OnyxEngine/Rendering/Data/PipelineState.h>
#include <OnyxEngine/Rendering/Passes/ARenderPass.h>
#include <OnyxEngine/Rendering/Passes/DebugPass.h>

#include "Game/Rendering/ChunkRenderer.h"
#include "Game/Rendering/WorldRenderContext.h"

namespace Game::Rendering
{
	class WorldOpaquePass : public OnyxEngine::Rendering::Passes::ARenderPass
	{
	public:
		WorldOpaquePass(OnyxEngine::Rendering::Renderer& p_renderer, WorldRenderContext& p_context);
		~WorldOpaquePass() override = default;

		void Initialize();
		void Shutdown();

		void SetDebugPass(OnyxEngine::Rendering::Passes::DebugPass* p_debugPass) { m_debugPass = p_debugPass; }

		void OnBeginFrame(const OnyxEngine::Rendering::FrameInfo& p_frameInfo) override {}
		void OnEndFrame() override {}
		void Draw(OnyxEngine::Rendering::Data::PipelineState p_pso, OnyxEngine::SceneSystem::AScene* p_scene) override;

		ChunkRenderer& GetChunkRenderer() { return m_chunkRenderer; }

	private:
		WorldRenderContext& m_context;
		ChunkRenderer m_chunkRenderer;
		OnyxEngine::Rendering::Passes::DebugPass* m_debugPass = nullptr;
		OnyxEngine::Rendering::Data::PipelineState m_opaqueState;
	};
}
