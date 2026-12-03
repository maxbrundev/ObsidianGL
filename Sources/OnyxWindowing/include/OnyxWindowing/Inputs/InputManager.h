#pragma once

#include <unordered_map>

#include "OnyxWindowing/Context/Window.h"

#include "OnyxWindowing/Inputs/EKey.h"
#include "OnyxWindowing/Inputs/EKeyState.h"
#include "OnyxWindowing/Inputs/EMouseButton.h"
#include "OnyxWindowing/Inputs/EMouseButtonState.h"

namespace OnyxWindowing::Inputs
{
	class InputManager
	{
	public:
		InputManager(Context::Device& p_device, Context::Window& p_window);
		~InputManager();

		EKeyState GetKeyState(EKey p_key) const;

		EMouseButtonState GetMouseButtonState(EMouseButton p_button) const;

		bool IsKeyPressed(EKey p_key) const;
		bool IsKeyReleased(EKey p_key) const;

		bool IsMouseButtonPressed(EMouseButton p_button) const;
		bool IsMouseButtonReleased(EMouseButton p_button) const;

		std::pair<float, float> GetMousePosition() const;
		std::pair<float, float> GetMouseRelativeMovement() const;
		float GetMouseWheel() const;

		void LockMouse() const;
		void UnlockMouse() const;

		bool IsMouseLocked() const;

		void Clear();

	private:
		void OnKeyPressed(int p_key);
		void OnKeyReleased(int p_key);
		void OnMouseButtonPressed(int p_button);
		void OnMouseButtonReleased(int p_button);
		void OnMouseMoved(std::pair<float, float> p_motion);
		void OnMouseWheel(float p_wheel);

	private:
		Context::Device& m_device;
		Context::Window& m_window;

		uint64_t m_keyPressedListener;
		uint64_t m_keyReleasedListener;
		uint64_t m_mouseButtonPressedListener;
		uint64_t m_mouseButtonReleasedListener;
		uint64_t m_mouseMovedListener;
		uint64_t m_mouseWheelListener;

		std::unordered_map<EKey, EKeyState> m_keyEvents;
		std::unordered_map<EMouseButton, EMouseButtonState> m_mouseButtonEvents;
		std::pair<float, float> m_mouseRelativeMovement;
		float m_mouseWheel;
	};
}