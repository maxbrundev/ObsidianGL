#include "OnyxEngine/Resources/Loaders/ShaderLoader.h"

#include "OnyxEngine/Debug/Logger.h"
#include "OnyxEngine/RHI/ShaderStage.h"
#include "OnyxEngine/RHI/ShaderProgram.h"
#include "OnyxEngine/Rendering/Settings/EShaderType.h"

OnyxEngine::Resources::GLShader* OnyxEngine::Resources::Loaders::ShaderLoader::CreateFromSource(const std::string& p_vertexSource, const std::string& p_fragmentSource)
{
	RHI::ShaderStage vertexStage(Rendering::Settings::EShaderType::VERTEX);
	vertexStage.Upload(p_vertexSource);

	if (auto result = vertexStage.Compile(); !result.Success)
	{
		ONYX_LOG_ERROR("ShaderLoader: VERTEX shader compile error:\n" + result.Log);

		return nullptr;
	}

	RHI::ShaderStage fragmentStage(Rendering::Settings::EShaderType::FRAGMENT);
	fragmentStage.Upload(p_fragmentSource);

	if (auto result = fragmentStage.Compile(); !result.Success)
	{
		ONYX_LOG_ERROR("ShaderLoader: FRAGMENT shader compile error:\n" + result.Log);

		return nullptr;
	}

	auto* shader = new GLShader();

	shader->m_program.Attach(vertexStage);
	shader->m_program.Attach(fragmentStage);

	auto linkResult = shader->m_program.Link();

	shader->m_program.Detach(vertexStage);
	shader->m_program.Detach(fragmentStage);

	if (!linkResult.Success)
	{
		ONYX_LOG_ERROR("ShaderLoader: program link error:\n" + linkResult.Log);
		delete shader;

		return nullptr;
	}

	shader->QueryUniforms();

	return shader;
}

bool OnyxEngine::Resources::Loaders::ShaderLoader::Destroy(GLShader*& p_shader)
{
	if (p_shader)
	{
		delete p_shader;
		p_shader = nullptr;

		return true;
	}

	return false;
}
