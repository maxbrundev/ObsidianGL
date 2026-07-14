#pragma once

#include <OnyxRendering/Data/Frustum.h>

namespace Game::Rendering
{
	class ChunkRenderer;

	struct WorldRenderContext
	{
		ChunkRenderer* ChunkRenderer = nullptr;

		bool UseProgram = true;

		bool FrustumFrozen = false;
		OnyxRendering::Data::Frustum FrozenFrustum;

		void ToggleProgram() { UseProgram = !UseProgram; }

		void ToggleFrustumFreeze(const OnyxRendering::Data::Frustum& p_current)
		{
			FrustumFrozen = !FrustumFrozen;

			if (FrustumFrozen)
			{
				FrozenFrustum = p_current;
			}
		}

		const OnyxRendering::Data::Frustum& GetActiveFrustum(const OnyxRendering::Data::Frustum& p_current) const
		{
			return FrustumFrozen ? FrozenFrustum : p_current;
		}
	};
}
