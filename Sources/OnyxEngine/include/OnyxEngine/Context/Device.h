#pragma once

#include <string>

#include "OnyxEngine/Eventing/Event.h"
#include "OnyxEngine/API/Export.h"

#include "SDL3/SDL_events.h"

namespace OnyxEngine::Context
{
	class ONYXENGINE_API Device
	{
	public:
		Eventing::Event<int> KeyPressedEvent;
		Eventing::Event<int> KeyReleasedEvent;
		Eventing::Event<int> MouseButtonPressedEvent;
		Eventing::Event<int> MouseButtonReleasedEvent;
		Eventing::Event<std::pair<float, float>> MouseMovedEvent;
		Eventing::Event<float> MouseWheelEvent;
		Eventing::Event<std::string> DropFileEvent;

		Eventing::Event<> CloseEvent;

		Eventing::Event<uint32_t, uint32_t> ResizeEvent;

		Device();
		~Device();

		void PollEvents();

		void DispatchEvent(const SDL_Event& p_event);

		uint64_t GetTicks() const;

	private:
		void InitializeSDL();
	};
}
