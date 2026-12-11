#ifndef __TKESTRUCT_HPP__
#define __TKESTRUCT_HPP__

namespace ProcessorStruct {
	struct EXP {
        double tke = -999.0;
        double pin_sum = -999.0;
    }; static const EXP DEFAULT_EXP_STRUCT;
} // namespace ProcessorStruct
#endif // !__TKESTRUCT_HPP__