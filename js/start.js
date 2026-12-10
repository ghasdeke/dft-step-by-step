/* The start page: the electron densities of the two examples, a helium atom and a hydrogen molecule. */
(function () {
'use strict';
const { $, ks, draw } = DFT;
DFT.figures({
  'index'() {
    const he = ks.helium('PBE'), h2 = ks.h2('PBE', 1.4);
    const paint = () => { draw.density($('cHe'), he, { z0: -4.4, z1: 4.4, bar: true }); draw.density($('cH2'), h2, { z0: -4.4, z1: 4.4 }); };
    paint(); draw.watch($('cHe'), paint);
  }
});
})();
