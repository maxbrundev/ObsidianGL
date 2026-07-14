#pragma once

#include "OnyxRendering/Data/EngineDrawableDescriptor.h"
#include "OnyxRendering/Settings/EPrimitiveMode.h"
#include "OnyxRendering/Resources/IMesh.h"
#include "OnyxRendering/Resources/Material.h"

namespace OnyxRendering::Entities
{
	struct Drawable
	{
		Resources::IMesh* Mesh = nullptr;
		Resources::Material* Material = nullptr;
		OnyxRendering::Settings::EPrimitiveMode PrimitiveMode = OnyxRendering::Settings::EPrimitiveMode::TRIANGLES;
		OnyxRendering::Data::EngineDrawableDescriptor EngineDescriptor;
	};
}
