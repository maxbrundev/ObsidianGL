#pragma once

#include "OnyxEngine/UI/Widgets/AWidget.h"
#include "OnyxEngine/UI/Widgets/WidgetContainer.h"

namespace OnyxEngine::UI::Widgets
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