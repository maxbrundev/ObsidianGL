#include "OnyxEngine/RHI/Software/SWVertexArray.h"

template<>
OnyxEngine::RHI::SWVertexArray::TVertexArray()
	: m_context{}
{
}

template<>
OnyxEngine::RHI::SWVertexArray::~TVertexArray()
{
}

template<>
bool OnyxEngine::RHI::SWVertexArray::IsValid() const
{
	return true;
}

template<>
void OnyxEngine::RHI::SWVertexArray::SetLayout(Rendering::Settings::VertexAttributeLayout p_attributes, VertexBuffer& p_vertexBuffer, IndexBuffer& p_indexBuffer)
{
}

template<>
void OnyxEngine::RHI::SWVertexArray::ResetLayout()
{
}

template<>
void OnyxEngine::RHI::SWVertexArray::Bind() const
{
}

template<>
void OnyxEngine::RHI::SWVertexArray::Unbind() const
{
}

template<>
uint32_t OnyxEngine::RHI::SWVertexArray::GetID() const
{
	return 0;
}
