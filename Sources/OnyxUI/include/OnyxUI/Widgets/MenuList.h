#pragma once

#include <string>

#include "OnyxTools/Eventing/Event.h"

#include "OnyxUI/Widgets/Group.h"

namespace OnyxUI::Widgets
{
	class MenuList : public Group
	{
	public:
		MenuList(const std::string& p_name, bool p_locked = false);
		virtual ~MenuList() override = default;

	protected:
		virtual void DrawImplementation() override;

	public:
		std::string Name;
		bool Locked;
		OnyxTools::Eventing::Event<> ClickedEvent;

	private:
		bool m_opened;
	};
}
