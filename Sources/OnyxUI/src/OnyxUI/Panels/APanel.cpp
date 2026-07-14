#include "OnyxUI/Panels/APanel.h"

void OnyxUI::Panels::APanel::Draw()
{
	if (Enabled)
	{
		DrawImplementation();
	}
}
