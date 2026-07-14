#pragma once

#include <cstdint>

namespace OnyxTools::Time
{
	class FPSCounter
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
