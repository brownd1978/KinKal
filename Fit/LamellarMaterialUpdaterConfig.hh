#ifndef KinKal_LamellarMaterialUpdaterConfig_hh
#define KinKal_LamellarMaterialUpdaterConfig_hh
//
//  Configuration of a LamellarMaterialUpdater (see LamellarMaterialUpdater.hh), which scales the non-additive effects of
//  a material divided into many thin layers
//
namespace KinKal {
  struct LamellarMaterialUpdaterConfig {
    double kloc_ = 0.62; // total ionization energy loss WRT the total-thickness MPV, in units of xi_T (Landau core mean)
    double kwidth_ = 1.72; // total ionization energy loss sigma, in units of xi_T (Landau core sigma)
    unsigned minxings_ = 5; // minimum number of selected crossings to scale
    int diag_ = 0; // diagnostic print level
  };
}
#endif
