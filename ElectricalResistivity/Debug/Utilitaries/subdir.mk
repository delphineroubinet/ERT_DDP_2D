################################################################################
# Automatically-generated file. Do not edit!
################################################################################

# Add inputs and outputs from these tool invocations to the build variables 
CPP_SRCS += \
../Utilitaries/FluxPoint2D.cpp \
../Utilitaries/Laplace_Stehfest.cpp \
../Utilitaries/Point_Cgal.cpp \
../Utilitaries/RandomNumber.cpp \
../Utilitaries/Segment.cpp \
../Utilitaries/Structures.cpp \
../Utilitaries/scale.cpp 

OBJS += \
./Utilitaries/FluxPoint2D.o \
./Utilitaries/Laplace_Stehfest.o \
./Utilitaries/Point_Cgal.o \
./Utilitaries/RandomNumber.o \
./Utilitaries/Segment.o \
./Utilitaries/Structures.o \
./Utilitaries/scale.o 

CPP_DEPS += \
./Utilitaries/FluxPoint2D.d \
./Utilitaries/Laplace_Stehfest.d \
./Utilitaries/Point_Cgal.d \
./Utilitaries/RandomNumber.d \
./Utilitaries/Segment.d \
./Utilitaries/Structures.d \
./Utilitaries/scale.d 


# Each subdirectory must supply rules for building sources it contributes
Utilitaries/%.o: ../Utilitaries/%.cpp
	@echo 'Building file: $<'
	@echo 'Invoking: GCC C++ Compiler'
	g++ -I/Developer/Library/Platform/CGAL-3.2.1/include -I/Developer/Library/Platform/CGAL-3.2.1/include/CGAL/config/msvc7 -I/Developer/Library/Platform/boost_1_49_0 -O0 -g3 -Wall -c -fmessage-length=0 -MMD -MP -MF"$(@:%.o=%.d)" -MT"$(@:%.o=%.d)" -o "$@" "$<"
	@echo 'Finished building: $<'
	@echo ' '


