#pragma once

#include <cstdint>
#include <string>
#include <unordered_map>
#include <mutex>

using ComponentKey = uint8_t;

class ComponentKeySystem
{
    static const ComponentKey k_dynamic_base;
    static const ComponentKey k_max_key;
    std::mutex m_mutex;
    ComponentKey m_next_dynamic_key;
    std::unordered_map<std::string, ComponentKey> m_id_to_key_map;
    
public:
    ComponentKeySystem();
    ~ComponentKeySystem();
    ComponentKeySystem(const ComponentKeySystem & other);

    void RegisterComponent(const std::string & component_id);
    void RegisterComponent(const std::string & component_id, ComponentKey component_key);
    ComponentKey GetComponentKey(const std::string & component_id);
};
