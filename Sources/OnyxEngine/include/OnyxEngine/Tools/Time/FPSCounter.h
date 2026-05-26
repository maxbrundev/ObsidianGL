#pragma once

#include <cstdint>

#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Tools::Time
{
	class ONYXENGINE_API FPSCounter
	{
	public:
		void Update(float p_deltaTime);
		float GetFPS() const;

	private:
		float m_elapsed = 0.0f;
		uint32_t m_frames = 0;
		float m_fps = 0.0f;
	};
}
