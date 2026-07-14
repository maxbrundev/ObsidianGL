#shader vertex
#version 450 core
layout(location = 0) in vec3 aPosition;

layout(std140, binding = 0) uniform EngineUBO
{
    mat4 ubo_Model;
    mat4 ubo_View;
    mat4 ubo_Projection;
    vec3 ubo_ViewPos;
    float ubo_Time;
};

out vec3 vDirection;

void main() {
    vDirection = aPosition;
    gl_Position = ubo_Projection * ubo_View * ubo_Model * vec4(aPosition, 1.0);
}

#shader fragment
#version 450 core
in vec3 vDirection;

uniform samplerCube uSkybox;

out vec4 FragColor;

void main() {
    FragColor = texture(uSkybox, vDirection);
}
