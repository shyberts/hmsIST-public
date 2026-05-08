#ifndef	 _fft_util_H
#define	 _fft_util_H	1
void    f_cs50percent( fftw_complex *f, int whole );
void    f_invert( fftw_complex *f, int whole );

void	set_fftw_1D_mod( double* fftd_1d_mod, float* fftd_1d_profilei, param_t *p, sampling_t* s );
void	fftw_1D_modify( fftw_complex* fftw_1D_data, double* modify, int sign, param_t *p );

double	residual_1D( fftw_complex* f, param_t *p );
void	threshold_1D( fftw_complex* f, fftw_complex* d, double t, param_t *p );
double	find_threshold_1D( fftw_complex* f, param_t *p );

double	residual_2D( fftw_quart* f, param_t *p );
void	threshold_2D( fftw_quart* f, fftw_quart* d, double t, param_t *p );
double	find_threshold_2D( fftw_quart* f, param_t *p );

double	residual_3D( fftw_oct* f, param_t *p );
void	threshold_3D( fftw_oct* f, fftw_oct* d, double t, param_t *p );
double	find_threshold_3D( fftw_oct* f, param_t *p );

double	residual_4D( fftw_hex* f, param_t *p );
void	threshold_4D( fftw_hex* f, fftw_hex* d, double t, param_t *p );
double	find_threshold_4D( fftw_hex* f, param_t *p );

void	copy_1D( fftw_complex* fftw_a, fftw_complex* fftw_b, param_t *p );
void	copy_2D( fftw_quart* fftw_a, fftw_quart* fftw_b, param_t *p );
void	copy_3D( fftw_oct* fftw_a, fftw_oct* fftw_b, param_t *p );
void	copy_4D( fftw_hex* fftw_a, fftw_hex* fftw_b, param_t *p );

void	reset_1D( fftw_complex* fftw_a, ivect_t missing, double mult, int resetZF, param_t *p );
void	reset_2D( fftw_quart* fftw_a, ivect_t missing, double mult, int resetZF, param_t *p );
void	reset_3D( fftw_oct* fftw_a, ivect_t missing, double mult, int resetZF, param_t *p  );
void	reset_4D( fftw_hex* fftw_a, ivect_t missing, double mult, int resetZF, param_t *p  );

void	replaceV_1D( fftw_complex* fftw_a, fftw_complex* fftw_b, ivect_t missing, double mult, int reset_ZF, param_t *p );
void	replaceV_2D( fftw_quart* fftw_a, fftw_quart* fftw_b, ivect_t missing, double mult, int reset_ZF, param_t *p );
void	replaceV_3D( fftw_oct* fftw_a, fftw_oct* fftw_b, ivect_t missing, double mult, int reset_ZF, param_t *p );
void	replaceV_4D( fftw_hex* fftw_a, fftw_hex* fftw_b, ivect_t missing, double mult, int reset_ZF, param_t *p );

#endif	 /* _fft_util_H */
