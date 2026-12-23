#pragma once
#include <string>
namespace rhbm_gem { class ModelObject;
namespace stage_result_io {
std::string Encode(const ModelObject &);
void Decode(ModelObject &, const std::string &, bool legacy = false);
void Validate(const ModelObject &);
}}
