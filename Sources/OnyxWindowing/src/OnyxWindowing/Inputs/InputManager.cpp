#include "OnyxWindowing/Inputs/InputManager.h"

#include <SDL3/SDL.h>

OnyxWindowing::Inputs::InputManager::InputManager(Context::Device& p_device, Context::Window& p_window) : m_device(p_device), m_window(p_window), m_mouseWheel(0.0f)
{
	m_keyPressedListener = m_device.KeyPressedEvent.AddListener(std::bind(&InputManager::OnKeyPressed, this, std::placeholders::_1));
	m_keyReleasedListener = m_device.KeyReleasedEvent.AddListener(std::bind(&InputManager::OnKeyReleased, this, std::placeholders::_1));
	m_mouseButtonPressedListener = m_device.MouseButtonPressedEvent.AddListener(std::bind(&InputManager::OnMouseButtonPressed, this, std::placeholders::_1));
	m_mouseButtonReleasedListener = m_device.MouseButtonReleasedEvent.AddListener(std::bind(&InputManager::OnMouseButtonReleased, this, std::placeholders::_1));
	m_mouseMovedListener = m_device.MouseMovedEvent.AddListener(std::bind(&InputManager::OnMouseMoved, this, std::placeholders::_1));
	m_mouseWheelListener = m_device.MouseWheelEvent.AddListener(std::bind(&InputManager::OnMouseWheel, this, std::placeholders::_1));
}

OnyxWindowing::Inputs::InputManager::~InputManager()
{
	m_device.KeyPressedEvent.RemoveListener(m_keyPressedListener);
	m_device.KeyReleasedEvent.RemoveListener(m_keyReleasedListener);
	m_device.MouseButtonPressedEvent.RemoveListener(m_mouseButtonPressedListener);
	m_device.MouseButtonReleasedEvent.RemoveListener(m_mouseButtonReleasedListener);
	m_device.MouseMovedEvent.RemoveListener(m_mouseMovedListener);
	m_device.MouseWheelEvent.RemoveListener(m_mouseWheelListener);
}

OnyxWindowing::Inputs::EKeyState OnyxWindowing::Inputs::InputManager::GetKeyState(EKey p_key) const
{
	const bool* keys = SDL_GetKeyboardState(nullptr);

	if (keys[static_cast<SDL_Scancode>(p_key)])
	{
		return EKeyState::KEY_DOWN;
	}

	return EKeyState::KEY_UP;
}

OnyxWindowing::Inputs::EMouseButtonState OnyxWindowing::Inputs::InputManager::GetMouseButtonState(EMouseButton p_button) const
{
	uint32_t state = SDL_GetMouseState(nullptr, nullptr);

	if (state & SDL_BUTTON_MASK(static_cast<int>(p_button)))
	{
		return EMouseButtonState::MOUSE_DOWN;
	}

	return EMouseButtonState::MOUSE_UP;
}

bool OnyxWindowing::Inputs::InputManager::IsKeyPressed(EKey p_key) const
{
	return m_keyEvents.find(p_key) != m_keyEvents.end() && m_keyEvents.at(p_key) == EKeyState::KEY_PRESSED;
}

bool OnyxWindowing::Inputs::InputManager::IsKeyReleased(EKey p_key) const
{
	return m_keyEvents.find(p_key) != m_keyEvents.end() && m_keyEvents.at(p_key) == EKeyState::KEY_RELEASED;
}

bool OnyxWindowing::Inputs::InputManager::IsMouseButtonPressed(EMouseButton p_button) const
{
	return m_mouseButtonEvents.find(p_button) != m_mouseButtonEvents.end() && m_mouseButtonEvents.at(p_button) == EMouseButtonState::MOUSE_DOWN;
}

bool OnyxWindowing::Inputs::InputManager::IsMouseButtonReleased(EMouseButton p_button) const
{
	return m_mouseButtonEvents.find(p_button) != m_mouseButtonEvents.end() && m_mouseButtonEvents.at(p_button) == EMouseButtonState::MOUSE_UP;
}

std::pair<float, float> OnyxWindowing::Inputs::InputManager::GetMousePosition() const
{
	std::pair<float, float> result;
	SDL_GetMouseState(&result.first, &result.second);

	return result;
}

std::pair<float, float> OnyxWindowing::Inputs::InputManager::GetMouseRelativeMovement() const
{
	return m_mouseRelativeMovement;
}

float OnyxWindowing::Inputs::InputManager::GetMouseWheel() const
{
	return m_mouseWheel;
}

void OnyxWindowing::Inputs::InputManager::LockMouse() const
{
	m_window.SetRelativeMouseMode(true);
}

void OnyxWindowing::Inputs::InputManager::UnlockMouse() const
{
	m_window.SetRelativeMouseMode(false);
}

bool OnyxWindowing::Inputs::InputManager::IsMouseLocked() const
{
	return m_window.GetRelativeMouseMode();
}

void OnyxWindowing::Inputs::InputManager::Clear()
{
	m_keyEvents.clear();
	m_mouseButtonEvents.clear();

	m_mouseRelativeMovement = { 0.0f, 0.0f };
	m_mouseWheel = 0.0f;
}

void OnyxWindowing::Inputs::InputManager::OnKeyPressed(int p_key)
{
	m_keyEvents[static_cast<EKey>(p_key)] = EKeyState::KEY_PRESSED;
}

void OnyxWindowing::Inputs::InputManager::OnKeyReleased(int p_key)
{
	m_keyEvents[static_cast<EKey>(p_key)] = EKeyState::KEY_RELEASED;
}

void OnyxWindowing::Inputs::InputManager::OnMouseButtonPressed(int p_button)
{
	m_mouseButtonEvents[static_cast<EMouseButton>(p_button)] = EMouseButtonState::MOUSE_DOWN;
}

void OnyxWindowing::Inputs::InputManager::OnMouseButtonReleased(int p_button)
{
	m_mouseButtonEvents[static_cast<EMouseButton>(p_button)] = EMouseButtonState::MOUSE_UP;
}

void OnyxWindowing::Inputs::InputManager::OnMouseMoved(std::pair<float, float> p_motion)
{
	m_mouseRelativeMovement.first += p_motion.first;
	m_mouseRelativeMovement.second += p_motion.second;
}

void OnyxWindowing::Inputs::InputManager::OnMouseWheel(float p_wheel)
{
	m_mouseWheel += p_wheel;
}
