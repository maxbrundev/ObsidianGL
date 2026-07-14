#pragma once

#include "OnyxUI/Widgets/AWidget.h"
#include "OnyxTools/Eventing/Event.h"

namespace OnyxUI::Widgets
{
	class AButton : public AWidget
	{
	public:
		AButton() = default;
		virtual ~AButton() override = default;

	protected:
		virtual void DrawImplementation() override = 0;

	public:
		OnyxTools::Eventing::Event<> ClickedEvent;
	};
}