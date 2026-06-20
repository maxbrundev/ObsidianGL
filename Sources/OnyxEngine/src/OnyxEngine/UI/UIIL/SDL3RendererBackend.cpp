#include "OnyxEngine/UI/UIIL/SDL3RendererBackend.h"

#include <SDL3/SDL.h>

#include "OnyxEngine/ImGUI/imgui.h"
#include "OnyxEngine/ImGUI/imgui_impl_sdl3.h"
#include "OnyxEngine/ImGUI/imgui_impl_sdlrenderer3.h"

OnyxEngine::UI::UIIL::SDL3RendererBackend::SDL3RendererBackend(void* p_window, void* p_renderer) :
m_window(p_window),
m_renderer(p_renderer)
{
}

bool OnyxEngine::UI::UIIL::SDL3RendererBackend::Initialize()
{
	SDL_Window* window = static_cast<SDL_Window*>(m_window);
	SDL_Renderer* renderer = static_cast<SDL_Renderer*>(m_renderer);

	if (!ImGui_ImplSDL3_InitForSDLRenderer(window, renderer))
	{
		return false;
	}

	return ImGui_ImplSDLRenderer3_Init(renderer);
}

void OnyxEngine::UI::UIIL::SDL3RendererBackend::Shutdown()
{
	ImGui_ImplSDLRenderer3_Shutdown();
	ImGui_ImplSDL3_Shutdown();
}

void OnyxEngine::UI::UIIL::SDL3RendererBackend::NewFrame()
{
	ImGui_ImplSDLRenderer3_NewFrame();
	ImGui_ImplSDL3_NewFrame();
}

void OnyxEngine::UI::UIIL::SDL3RendererBackend::RenderDrawData()
{
	SDL_Renderer* renderer = static_cast<SDL_Renderer*>(m_renderer);
	ImGui_ImplSDLRenderer3_RenderDrawData(ImGui::GetDrawData(), renderer);
}

void OnyxEngine::UI::UIIL::SDL3RendererBackend::ProcessEvent(const void* p_event)
{
	ImGui_ImplSDL3_ProcessEvent(static_cast<const SDL_Event*>(p_event));
}
