#ifndef	 _fft_full_H
#define	 _fft_full_H	1

void	fftw_1D( fftw_complex* fftw_1D_in, fftw_complex* fftw_1D_fft, int sign, param_t *p, super_t s );
void	fftw_2D( fftw_quart* fftw_2D_in, fftw_quart* fftw_2D_fft, int sign, param_t *p );
void	fftw_3D( fftw_oct* fftw_3D_in, fftw_oct* fftw_3D_fft, int sign, param_t *p );
void	fftw_4D( fftw_hex* fftw_4D_in, fftw_hex* fftw_4D_fft, int sign, param_t *p );

#endif	 /* _fft_full_H */
