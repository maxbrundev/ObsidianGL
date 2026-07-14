#pragma once

#include <string>

#include "OnyxTools/Eventing/Event.h"

#include "OnyxUI/Widgets/DataWidget.h"

namespace OnyxUI::Widgets
{
	class Selectable : public DataWidget<bool>
	{
	public:
		Selectable(const std::string& p_label = "", bool p_selected = false, bool p_disabled = false);
		virtual ~Selectable() override = default;

	protected:
		void DrawImplementation() override;

	public:
		std::string Label;
		bool Selected;

		OnyxTools::Eventing::Event<> ClickedEvent;
	};
}