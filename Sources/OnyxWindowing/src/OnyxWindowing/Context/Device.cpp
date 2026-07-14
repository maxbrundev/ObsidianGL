#include "OnyxWindowing/Context/Device.h"

#include <stdexcept>

#include <SDL3/SDL.h>

OnyxWindowing::Context::Device::Device()
{
	InitializeSDL();
}

void OnyxWindowing::Context::Device::InitializeSDL()
{
	if (!SDL_Init(SDL_INIT_VIDEO | SDL_INIT_EVENTS))
	{
		SDL_Quit();

		throw std::runtime_error("Failed to Init SDL");
	}
}

OnyxWindowing::Context::Device::~Device()
{
	SDL_Quit();
}

void OnyxWindowing::Context::Device::PollEvents()
{
	float mouseRelativeX = 0.0f;
	float mouseRelativeY = 0.0f;
	float wheelDelta = 0.0f;

	SDL_Event event;

	while (SDL_PollEvent(&event))
	{
		switch (event.type)
		{
		case SDL_EVENT_KEY_DOWN:
			if (event.key.repeat == 0)
			{
				KeyPressedEvent.Invoke(event.key.scancode);
			}
			break;

		case SDL_EVENT_KEY_UP:
			KeyReleasedEvent.Invoke(event.key.scancode);
			break;

		case SDL_EVENT_MOUSE_BUTTON_DOWN:
			MouseButtonPressedEvent.Invoke(event.button.button);
			break;

		case SDL_EVENT_MOUSE_BUTTON_UP:
			MouseButtonReleasedEvent.Invoke(event.button.button);
			break;

		case SDL_EVENT_QUIT:
			CloseEvent.Invoke();
			break;

		case SDL_EVENT_WINDOW_RESIZED:
			ResizeEvent.Invoke(event.window.data1, event.window.data2);
			break;

		case SDL_EVENT_MOUSE_MOTION:
			mouseRelativeX += event.motion.xrel;
			mouseRelativeY += event.motion.yrel;
			break;

		case SDL_EVENT_MOUSE_WHEEL:
			wheelDelta += event.wheel.y;
			break;

		case SDL_EVENT_DROP_FILE:
			DropFileEvent.Invoke(std::string(event.drop.data));
			break;

		default:
			break;
		}
	}

	MouseMovedEvent.Invoke({ mouseRelativeX, mouseRelativeY });
	MouseWheelEvent.Invoke(wheelDelta);
}

uint64_t OnyxWindowing::Context::Device::GetTicks() const
{
	return SDL_GetTicks();
}

void OnyxWindowing::Context::Device::DispatchEvent(const SDL_Event& p_event)
{
	switch (p_event.type)
	{
	case SDL_EVENT_KEY_DOWN:
		if (p_event.key.repeat == 0)
		{
			KeyPressedEvent.Invoke(p_event.key.scancode);
		}
		break;

	case SDL_EVENT_KEY_UP:
		KeyReleasedEvent.Invoke(p_event.key.scancode);
		break;

	case SDL_EVENT_MOUSE_BUTTON_DOWN:
		MouseButtonPressedEvent.Invoke(p_event.button.button);
		break;

	case SDL_EVENT_MOUSE_BUTTON_UP:
		MouseButtonReleasedEvent.Invoke(p_event.button.button);
		break;

	case SDL_EVENT_QUIT:
		CloseEvent.Invoke();
		break;

	case SDL_EVENT_WINDOW_RESIZED:
		ResizeEvent.Invoke(p_event.window.data1, p_event.window.data2);
		break;

	case SDL_EVENT_MOUSE_MOTION:
		MouseMovedEvent.Invoke({ p_event.motion.xrel, p_event.motion.yrel });
		break;

	case SDL_EVENT_MOUSE_WHEEL:
		MouseWheelEvent.Invoke(p_event.wheel.y);
		break;

	case SDL_EVENT_DROP_FILE:
		DropFileEvent.Invoke(std::string(p_event.drop.data));
		break;

	default:
		break;
	}
}