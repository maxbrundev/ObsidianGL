#pragma once

#include <chrono>

#include "OnyxEngine/API/Export.h"

namespace OnyxEngine::Tools::Time
{
	class ONYXENGINE_API Clock
	{
	public:
		void Update();

		float GetFrameRate() const;
		float GetDeltaTime() const;
		float GetTimeSinceStart() const;

	private:
		void Initialize();

	private:
		bool m_isInitialized = false;

		std::chrono::steady_clock::time_point m_currentTime;
		std::chrono::steady_clock::time_point m_lastTime;
		std::chrono::duration<double> m_elapsedTime;

		float m_timeScale = 1.0f;
		float m_deltaTime = 0.0f;
		float m_timeSinceStart = 0.0f;
	};
}
