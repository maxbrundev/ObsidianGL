#pragma once

#include <OnyxRendering/Data/PipelineState.h>
#include <OnyxRendering/Core/ARenderPass.h>
#include <OnyxCore/Rendering/Passes/DebugPass.h>

#include "Game/Rendering/ChunkRenderer.h"
#include "Game/Rendering/WorldRenderContext.h"

namespace Game::Rendering
{
	class WorldOpaquePass : public OnyxRendering::Core::ARenderPass
	{
	public:
		WorldOpaquePass(OnyxRendering::Core::Renderer& p_renderer, WorldRenderContext& p_context);
		~WorldOpaquePass() override = default;

		void Initialize();
		void Shutdown();

		void SetDebugPass(OnyxCore::Rendering::Passes::DebugPass* p_debugPass) { m_debugPass = p_debugPass; }

		ChunkRenderer& GetChunkRenderer() { return m_chunkRenderer; }

	protected:
		void Draw(OnyxRendering::Data::PipelineState p_pipelineState) override;

	private:
		WorldRenderContext& m_context;
		ChunkRenderer m_chunkRenderer;
		OnyxCore::Rendering::Passes::DebugPass* m_debugPass = nullptr;
		OnyxRendering::Data::PipelineState m_opaqueState;
	};
}
