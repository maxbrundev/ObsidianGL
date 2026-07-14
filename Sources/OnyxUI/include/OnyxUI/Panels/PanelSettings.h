#pragma once

#include "OnyxRendering/Data/Color.h"

struct ImFont;

namespace OnyxUI::Panels
{
	struct PanelSettings
	{
		bool Closable = false;
		bool Resizable = true;
		bool Movable = true;
		bool Scrollable = true;
		bool HideBackground = false;
		bool ForceHorizontalScrollbar = false;
		bool ForceVerticalScrollbar = false;
		bool AllowHorizontalScrollbar = false;
		bool BringToFrontOnFocus = true;
		bool Collapsable = false;
		bool AllowInputs = true;
		bool TitleBar = true;
		bool AutoSize = false;
		bool MenuBar = false;

		ImFont* TitleFont = nullptr;
		bool HasTitleColor = false;
		OnyxRendering::Data::Color TitleColor;
	};
}