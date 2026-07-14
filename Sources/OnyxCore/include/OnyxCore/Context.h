#pragma once

#include <memory>

#include "OnyxWindowing/Context/Device.h"
#include "OnyxWindowing/Context/IDisplay.h"
#include "OnyxWindowing/Context/SDLDisplay.h"
#include "OnyxWindowing/Context/SDLDriver.h"
#include "OnyxWindowing/Context/Window.h"
#include "OnyxWindowing/Context/Settings/SDLDriverSettings.h"
#include "OnyxWindowing/Context/Settings/WindowSettings.h"

#include "OnyxWindowing/Inputs/InputManager.h"

#include "OnyxCore/Managers/MaterialManager.h"
#include "OnyxCore/Managers/ModelManager.h"
#include "OnyxCore/Managers/ShaderManager.h"
#include "OnyxCore/Managers/TextureManager.h"

#include "OnyxRendering/RHI/EBackendType.h"
#include "OnyxRendering/Driver.h"

#include "OnyxCore/SceneSystem/SceneManager.h"

#include "OnyxUI/Canvas.h"
#include "OnyxUI/Core/UIManager.h"


namespace OnyxCore
{
	class Context
	{
	public:
#if defined(ONYX_BACKEND_OPENGL)
		static constexpr OnyxRendering::RHI::EBackendType DefaultBackend = OnyxRendering::RHI::EBackendType::OpenGL;
#else
		static constexpr OnyxRendering::RHI::EBackendType DefaultBackend = OnyxRendering::RHI::EBackendType::ObsidianGL;
#endif

		Context(const OnyxWindowing::Context::Settings::WindowSettings& p_windowSettings, const OnyxWindowing::Context::Settings::SDLDriverSettings& p_driverSettings);

		~Context();

		std::unique_ptr<OnyxWindowing::Context::Device> Device;
		std::unique_ptr<OnyxWindowing::Context::Window> Window;
		std::unique_ptr<OnyxWindowing::Context::SDLDriver> SDLDriver;
		std::unique_ptr<OnyxWindowing::Context::IDisplay> Display;
		std::unique_ptr<OnyxRendering::Driver> Driver;
		std::unique_ptr<OnyxWindowing::Inputs::InputManager> InputManager;

		std::unique_ptr<Managers::ModelManager> ModelManager;
		std::unique_ptr<Managers::ShaderManager> ShaderManager;
		std::unique_ptr<Managers::TextureManager> TextureManager;
		std::unique_ptr<Managers::MaterialManager> MaterialManager;

		SceneSystem::SceneManager SceneManager;

		OnyxUI::Canvas Canvas;
		std::unique_ptr<OnyxUI::Core::UIManager> UIManager;
	};
}
