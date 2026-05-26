#include "OnyxEngine/Tools/Time/Clock.h"

void OnyxEngine::Tools::Time::Clock::Initialize()
{
	m_deltaTime = 0.0f;

	m_currentTime = std::chrono::steady_clock::now();
	m_lastTime = m_currentTime;

	m_isInitialized = true;
}

void OnyxEngine::Tools::Time::Clock::Update()
{
	m_currentTime = std::chrono::steady_clock::now();
	m_elapsedTime = m_currentTime - m_lastTime;

	m_lastTime = m_currentTime;

	if (m_isInitialized)
	{
		m_deltaTime = m_elapsedTime.count() > 0.1 ? 0.1f : static_cast<float>(m_elapsedTime.count());
		m_timeSinceStart += m_deltaTime * m_timeScale;
	}
	else
	{
		Initialize();
	}
}

float OnyxEngine::Tools::Time::Clock::GetFrameRate() const
{
	return 1.0f / m_deltaTime;
}

float OnyxEngine::Tools::Time::Clock::GetDeltaTime() const
{
	return m_deltaTime * m_timeScale;
}

float OnyxEngine::Tools::Time::Clock::GetTimeSinceStart() const
{
	return m_timeSinceStart;
}
