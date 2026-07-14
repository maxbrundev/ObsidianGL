#pragma once

namespace OnyxRendering::Data
{
	struct StateMask
	{
		bool DepthWriting = true;
		bool DepthTest = true;
		bool ColorWriting = true;
		bool Blendable = false;
		bool BackFaceCulling = true;
		bool FrontFaceCulling = false;
	};
}
