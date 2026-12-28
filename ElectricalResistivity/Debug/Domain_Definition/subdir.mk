################################################################################
# Automatically-generated file. Do not edit!
################################################################################

# Add inputs and outputs from these tool invocations to the build variables 
CPP_SRCS += \
../Domain_Definition/Domain.cpp \
../Domain_Definition/ElectricProperties.cpp \
../Domain_Definition/FractureMesh.cpp \
../Domain_Definition/NetworkMeshes.cpp 

OBJS += \
./Domain_Definition/Domain.o \
./Domain_Definition/ElectricProperties.o \
./Domain_Definition/FractureMesh.o \
./Domain_Definition/NetworkMeshes.o 

CPP_DEPS += \
./Domain_Definition/Domain.d \
./Domain_Definition/ElectricProperties.d \
./Domain_Definition/FractureMesh.d \
./Domain_Definition/NetworkMeshes.d 


# Each subdirectory must supply rules for building sources it contributes
Domain_Definition/%.o: ../Domain_Definition/%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: GCC C++ Compiler'
	g++ -I/Developer/Library/Platform/CGAL-3.2.1/include -I/Developer/Library/Platform/CGAL-3.2.1/include/CGAL/config/msvc7 -I/Developer/Library/Platform/boost_1_49_0 -I/Developer/Library/Platform/boost-numeric-bindings -I/Developer/Library/Platform/UMFPACK/Include -I/System/Library/Frameworks/GLUT.framework/Versions/A/Headers -I/System/Library/Frameworks/OpenGL.framework/Versions/A/Headers -O0 -g3 -Wall -c -fmessage-length=0 -MMD -MP -MF"$(@:%.o=%.d)" -MT"$(@:%.o=%.d)" -o "$@" "$<"
	@echo 'Finished building: $<'
	@echo ' '


