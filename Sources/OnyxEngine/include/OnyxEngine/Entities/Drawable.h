#pragma once

#include "OnyxEngine/Rendering/Data/EngineDrawableDescriptor.h"
#include "OnyxEngine/Rendering/Settings/EPrimitiveMode.h"
#include "OnyxEngine/Resources/IMesh.h"
#include "OnyxEngine/Resources/Material.h"

namespace OnyxEngine::Entities
{
	struct Drawable
	{
		Resources::IMesh* Mesh = nullptr;
		Resources::Material* Material = nullptr;
		Rendering::Settings::EPrimitiveMode PrimitiveMode = Rendering::Settings::EPrimitiveMode::TRIANGLES;
		Rendering::Data::EngineDrawableDescriptor EngineDescriptor;
	};
}
