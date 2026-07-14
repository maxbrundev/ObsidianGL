#pragma once

#include "OnyxUI/Widgets/AWidget.h"
#include "OnyxUI/Widgets/WidgetContainer.h"

namespace OnyxUI::Widgets
{
	class Group : public AWidget, public WidgetContainer
	{
	public:
		Group() = default;
		virtual ~Group() override = default;

	protected:
		virtual void DrawImplementation() override;
	};
}