#pragma once

#include <string>

#include "OnyxTools/Eventing/Event.h"

#include "SDL3/SDL_events.h"

namespace OnyxWindowing::Context
{
	class Device
	{
	public:
		OnyxTools::Eventing::Event<int> KeyPressedEvent;
		OnyxTools::Eventing::Event<int> KeyReleasedEvent;
		OnyxTools::Eventing::Event<int> MouseButtonPressedEvent;
		OnyxTools::Eventing::Event<int> MouseButtonReleasedEvent;
		OnyxTools::Eventing::Event<std::pair<float, float>> MouseMovedEvent;
		OnyxTools::Eventing::Event<float> MouseWheelEvent;
		OnyxTools::Eventing::Event<std::string> DropFileEvent;

		OnyxTools::Eventing::Event<> CloseEvent;

		OnyxTools::Eventing::Event<uint32_t, uint32_t> ResizeEvent;

		Device();
		~Device();

		void PollEvents();

		void DispatchEvent(const SDL_Event& p_event);

		uint64_t GetTicks() const;

	private:
		void InitializeSDL();
	};
}
