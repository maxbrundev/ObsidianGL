#include "OnyxRendering/RHI/Software/SWVertexArray.h"

template<>
OnyxRendering::RHI::SWVertexArray::TVertexArray()
	: m_context{}
{
}

template<>
OnyxRendering::RHI::SWVertexArray::~TVertexArray()
{
}

template<>
bool OnyxRendering::RHI::SWVertexArray::IsValid() const
{
	return true;
}

template<>
void OnyxRendering::RHI::SWVertexArray::SetLayout(OnyxRendering::Settings::VertexAttributeLayout p_attributes, VertexBuffer& p_vertexBuffer, IndexBuffer& p_indexBuffer)
{
}

template<>
void OnyxRendering::RHI::SWVertexArray::ResetLayout()
{
}

template<>
void OnyxRendering::RHI::SWVertexArray::Bind() const
{
}

template<>
void OnyxRendering::RHI::SWVertexArray::Unbind() const
{
}

template<>
uint32_t OnyxRendering::RHI::SWVertexArray::GetID() const
{
	return 0;
}
