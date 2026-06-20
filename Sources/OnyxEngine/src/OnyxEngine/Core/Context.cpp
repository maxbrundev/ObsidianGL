#include "OnyxEngine/Core/Context.h"

#include <SDL3/SDL.h>

#include "OnyxEngine/Context/OpenGLDisplay.h"
#include "OnyxEngine/Tools/Globals/ServiceLocator.h"
#include "OnyxEngine/UI/UIIL/SDL3GLBackend.h"
#include "OnyxEngine/UI/UIIL/SDL3RendererBackend.h"

OnyxEngine::Core::Context::Context(const OnyxEngine::Context::Settings::WindowSettings& p_windowSettings, const OnyxEngine::Context::Settings::SDLDriverSettings& p_driverSettings)
{
	Device = std::make_unique<OnyxEngine::Context::Device>();

	OnyxEngine::Context::Settings::WindowSettings windowSettings = p_windowSettings;

	if constexpr (DefaultBackend == RHI::EBackendType::OpenGL)
	{
		SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 4);
		SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 5);
		SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK, SDL_GL_CONTEXT_PROFILE_CORE);
		SDL_GL_SetAttribute(SDL_GL_DOUBLEBUFFER, 1);
		SDL_GL_SetAttribute(SDL_GL_DEPTH_SIZE, 24);
		windowSettings.ExtraFlags |= SDL_WINDOW_OPENGL;
	}

	Window = std::make_unique<OnyxEngine::Context::Window>(*Device, windowSettings);

	if constexpr (DefaultBackend == RHI::EBackendType::ObsidianGL)
	{
		SDLDriver = std::make_unique<OnyxEngine::Context::SDLDriver>(*Window, p_driverSettings);
		Display = std::make_unique<OnyxEngine::Context::SDLDisplay>(*SDLDriver, p_windowSettings.Width, p_windowSettings.Height);
	}
	else
	{
		Display = std::make_unique<OnyxEngine::Context::OpenGLDisplay>(Window->GetSDLWindow(), p_windowSettings.Width, p_windowSettings.Height);
	}

	Rendering::Settings::DriverSettings driverSettings;
	Driver = std::make_unique<Rendering::Driver>(driverSettings);
	InputManager = std::make_unique<Inputs::InputManager>(*Device, *Window);

	ModelManager = std::make_unique<Managers::ModelManager>();
	TextureManager = std::make_unique<Managers::TextureManager>();

	Tools::Globals::ServiceLocator::Provide(*Window);
	Tools::Globals::ServiceLocator::Provide(*InputManager);
	Tools::Globals::ServiceLocator::Provide(*Driver);
	Tools::Globals::ServiceLocator::Provide(*ModelManager);
	Tools::Globals::ServiceLocator::Provide(*TextureManager);

	if constexpr (DefaultBackend == RHI::EBackendType::OpenGL)
	{
		UIManager = std::make_unique<UI::Core::UIManager>(
			std::make_unique<UI::UIIL::SDL3GLBackend>(Window->GetSDLWindow()));
	}
	else
	{
		UIManager = std::make_unique<UI::Core::UIManager>(
			std::make_unique<UI::UIIL::SDL3RendererBackend>(Window->GetSDLWindow(), SDLDriver->GetRenderer()));
	}

	UIManager->SetCanvas(Canvas);
}
