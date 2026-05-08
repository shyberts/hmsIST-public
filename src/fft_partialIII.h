#ifndef	 _fft_partialIII_H
#define	 _fft_partialIII_H	1

void	fft_execute_fixIII( fftw_complex* fftw_in, fftw_complex* fftw_out, int fixI, int sign, int I_final, int twoI_final );

void	fftw_1D_fixIII_X( fftw_complex* fftw_1D_in, fftw_complex* fftw_1D_fft, int fixX, int sign, param_t *p );
void	fftw_2D_fixIII_Y( fftw_quart* fftw_2D_in, fftw_quart* fftw_2D_fft, int fixY, int sign, param_t *p );
void	fftw_3D_fixIII_Z( fftw_oct* fftw_3D_in, fftw_oct* fftw_3D_fft, int fixZ, int sign, param_t *p );
void	fftw_4D_fixIII_ZT( fftw_hex* fftw_4D_in, fftw_hex* fftw_4D_fft, int fixZ, int fixT, int sign, param_t *p );
#endif	 /* _fft_partialIII_H */
