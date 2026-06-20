#pragma once

#include "OnyxEngine/UI/Widgets/AWidget.h"

namespace OnyxEngine::UI::Widgets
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