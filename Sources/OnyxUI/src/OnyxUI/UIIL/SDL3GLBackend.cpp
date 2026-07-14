#include "OnyxUI/UIIL/SDL3GLBackend.h"

#include <SDL3/SDL.h>

#include "imgui.h"
#include "imgui_impl_sdl3.h"
#include "imgui_impl_opengl3.h"

OnyxUI::UIIL::SDL3GLBackend::SDL3GLBackend(void* p_window, void* p_glContext) :
m_window(p_window),
m_glContext(p_glContext)
{
}

bool OnyxUI::UIIL::SDL3GLBackend::Initialize()
{
	if (m_glContext == nullptr)
	{
		m_glContext = SDL_GL_GetCurrentContext();
	}

	SDL_Window* window = static_cast<SDL_Window*>(m_window);

	if (!ImGui_ImplSDL3_InitForOpenGL(window, m_glContext))
	{
		return false;
	}

	return ImGui_ImplOpenGL3_Init("#version 330");
}

void OnyxUI::UIIL::SDL3GLBackend::Shutdown()
{
	ImGui_ImplOpenGL3_Shutdown();
	ImGui_ImplSDL3_Shutdown();
}

void OnyxUI::UIIL::SDL3GLBackend::NewFrame()
{
	ImGui_ImplOpenGL3_NewFrame();
	ImGui_ImplSDL3_NewFrame();
}

void OnyxUI::UIIL::SDL3GLBackend::RenderDrawData()
{
	ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());
}

void OnyxUI::UIIL::SDL3GLBackend::ProcessEvent(const void* p_event)
{
	ImGui_ImplSDL3_ProcessEvent(static_cast<const SDL_Event*>(p_event));
}
