#include "OnyxUI/Panels/MenuBarContainer.h"

void OnyxUI::Panels::MenuBarContainer::DrawMenuBar()
{
	for (const auto& widget : m_menuWidgets)
	{
		widget->Draw();
	}
}

void OnyxUI::Panels::MenuBarContainer::RemoveAllMenuWidgets()
{
	m_menuWidgets.clear();
}