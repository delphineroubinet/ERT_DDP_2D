################################################################################
# Automatically-generated file. Do not edit!
################################################################################

# Add inputs and outputs from these tool invocations to the build variables 
CPP_SRCS += \
../Transport/Particle.cpp \
../Transport/Projection.cpp \
../Transport/Transfer.cpp \
../Transport/Transport.cpp 

OBJS += \
./Transport/Particle.o \
./Transport/Projection.o \
./Transport/Transfer.o \
./Transport/Transport.o 

CPP_DEPS += \
./Transport/Particle.d \
./Transport/Projection.d \
./Transport/Transfer.d \
./Transport/Transport.d 


# Each subdirectory must supply rules for building sources it contributes
Transport/%.o: ../Transport/%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: GCC C++ Compiler'
	g++ -I/Users/Shared/CGAL-3.2.1/include -I/Users/Shared/CGAL-3.2.1/include/CGAL/config/msvc7 -I../boost_1_49_0 -I/Developer/Library/Platform/CGAL-3.2.1/include -I/Developer/Library/Platform/CGAL-3.2.1/include/CGAL/config/msvc7 -I/Developer/Library/Platform/boost_1_49_0 -I/Developer/Library/Platform/boost-numeric-bindings -I/Developer/Library/Platform/UMFPACK/Include -I/System/Library/Frameworks/GLUT.framework/Versions/A/Headers -I/System/Library/Frameworks/OpenGL.framework/Versions/A/Headers -O3 -Wall -c -fmessage-length=0 -MMD -MP -MF"$(@:%.o=%.d)" -MT"$(@:%.o=%.d)" -o "$@" "$<"
	@echo 'Finished building: $<'
	@echo ' '


