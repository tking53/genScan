#ifndef __TKE_STRUCT_LINKDEF_HPP
#define __TKE_STRUCT_LINKDEF_HPP
#ifdef __CINT__

#pragma link C++ struct ProcessorStruct::EXP + ;
#pragma link C++ class std::vector < ProcessorStruct::EXP> + ;
#pragma link C++ class ROOT::VecOps::RVec < ProcessorStruct::EXP> + ;

#endif
#endif // __TKE_STRUCT_LINKDEF_HPP
