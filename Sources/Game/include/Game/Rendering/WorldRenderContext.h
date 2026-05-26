#pragma once

#include <OnyxEngine/Data/Frustum.h>

namespace Game::Rendering
{
	class ChunkRenderer;

	struct WorldRenderContext
	{
		ChunkRenderer* ChunkRenderer = nullptr;

		bool UseProgram = true;

		bool FrustumFrozen = false;
		OnyxEngine::Data::Frustum FrozenFrustum;

		void ToggleProgram() { UseProgram = !UseProgram; }

		void ToggleFrustumFreeze(const OnyxEngine::Data::Frustum& p_current)
		{
			FrustumFrozen = !FrustumFrozen;

			if (FrustumFrozen)
			{
				FrozenFrustum = p_current;
			}
		}

		const OnyxEngine::Data::Frustum& GetActiveFrustum(const OnyxEngine::Data::Frustum& p_current) const
		{
			return FrustumFrozen ? FrozenFrustum : p_current;
		}
	};
}
