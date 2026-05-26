#include "OnyxEngine/Tools/Time/FPSCounter.h"

void OnyxEngine::Tools::Time::FPSCounter::Update(float p_deltaTime)
{
	m_elapsed += p_deltaTime;
	++m_frames;

	if (m_elapsed >= 0.1f)
	{
		m_fps = 1.0f / (m_elapsed / static_cast<float>(m_frames));
		m_elapsed = 0.0f;
		m_frames = 0;
	}
}

float OnyxEngine::Tools::Time::FPSCounter::GetFPS() const
{
	return m_fps;
}
