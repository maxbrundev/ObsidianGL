#pragma once

#include "OnyxEngine/UI/Widgets/AWidget.h"
#include "OnyxEngine/Eventing/Event.h"

namespace OnyxEngine::UI::Widgets
{
	class AButton : public AWidget
	{
	public:
		AButton() = default;
		virtual ~AButton() override = default;

	protected:
		virtual void DrawImplementation() override = 0;

	public:
		Eventing::Event<> ClickedEvent;
	};
}