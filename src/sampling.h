#ifndef	 _sampling_H
#define	 _sampling_H	1

void	setAuto_sampling( arg_t *arg );
void	read_sampling( sampling_t *s, param_t *p, arg_t *arg );
void	read_sampling_direct( sampling_t *s, param_t *p, arg_t *arg );

void	setAuto_2D_sampling( arg_t *arg );
void	read_2D_sampling( sampling_t *s, param_t *p, arg_t *arg );
void	read_2D_sampling_direct( sampling_t *s, param_t *p, arg_t *arg );

void	setAuto_3D_sampling( arg_t *arg );
void	read_3D_sampling( sampling_t *s, param_t *p, arg_t *arg );
void	read_3D_sampling_direct( sampling_t *s, param_t *p, arg_t *arg );

void	setAuto_4D_sampling( arg_t *arg );
void	read_4D_sampling( sampling_t *s, param_t *p, arg_t *arg );

void	samplingFromZero( void* data_in, param_t* p, arg_t arg, sampling_t* s );
#endif	 /* _sampling_H */
