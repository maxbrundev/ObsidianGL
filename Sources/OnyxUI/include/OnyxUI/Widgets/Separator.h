#pragma once

#include "OnyxUI/Widgets/AWidget.h"

namespace OnyxUI::Widgets
{
	class Separator : public AWidget
	{
	public:
		Separator() = default;
		virtual ~Separator() override = default;

	protected:
		void DrawImplementation() override;
	};
}