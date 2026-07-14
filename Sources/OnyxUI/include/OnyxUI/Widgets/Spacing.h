#pragma once

#include <cstdint>

#include "OnyxUI/Widgets/AWidget.h"

namespace OnyxUI::Widgets
{
	class Spacing : public AWidget
	{
	public:
		Spacing(uint16_t p_spaces = 1);
		virtual ~Spacing() override = default;

	protected:
		void DrawImplementation() override;

	public:
		uint16_t Spaces;
	};
}
