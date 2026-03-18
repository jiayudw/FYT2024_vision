// Created by Chengfu Zou
// Copyright (C) FYT Vision Group. All rights reserved.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#include "rm_utils/math/trajectory_compensator.hpp"

namespace fyt {
bool TrajectoryCompensator::compensate(const Eigen::Vector3d &target_position,
                                       double &pitch) const noexcept {
  double target_height = target_position(2);
  // The iterative_height is used to calculate angle in each iteration
  double iterative_height = target_height;
  double impact_height = 0;
  double distance =
    std::sqrt(target_position(0) * target_position(0) + target_position(1) * target_position(1));
  double angle = std::atan2(target_height, distance);
  double dh = 0;
  // Iterate to find the right angle, which makes the impact height equal to the
  // target height
  for (int i = 0; i < iteration_times; ++i) {
    angle = std::atan2(iterative_height, distance);
    if (std::abs(angle) > M_PI / 2.5) {
      break;
    }
    impact_height = calculateTrajectory(distance, angle);
    dh = target_height - impact_height;
    if (std::abs(dh) < 0.01) {
      break;
    }
    iterative_height += dh;
  }
  if (std::abs(dh) > 0.01 || std::abs(angle) > M_PI / 2.5) {
    return false;
  }
  pitch = angle;
  return true;
}
bool HeroCompensator::compensate(const Eigen::Vector3d &target_position, double &pitch) const noexcept {
  double distance = std::sqrt(target_position(0) * target_position(0) + 
                              target_position(1) * target_position(1));
  double target_z = target_position(2);
  
  // 初始仰角 (直接瞄准目标的角度)
  double theta = std::atan2(target_z, distance); 
  double delta_z;
  
  // 华科开源的 42mm 弹丸空气动力学常数
  // 0.47(球体阻力系数) * 1.169(空气密度) * 截面积 / 2 / 0.041(质量)
  double k1 = 0.47 * 1.169 * (2 * M_PI * 0.02125 * 0.02125) / 2 / 0.041; 
  double v = velocity; // 读取的初速，英雄一般 15-16m/s
  double g = gravity;  // 9.8
  double flyTime;

  // 使用牛顿迭代法求解最佳仰角 (最多迭代100次)
  for (int i = 0; i < 100; i++) {
    // 计算带有空气阻力下的飞行时间
    flyTime = (std::exp(k1 * distance) - 1) / (k1 * v * std::cos(theta));
    
    // 计算当前仰角下，实际落点高度与目标高度的误差 delta_z
    delta_z = target_z - (v * std::sin(theta) * flyTime / std::cos(theta)) + 
              (0.5 * g * flyTime * flyTime / (std::cos(theta) * std::cos(theta)));
              
    // 精度达到 1mm 则认为收敛，退出迭代
    if (std::abs(delta_z) < 0.001) {
      pitch = theta;
      return true; 
    }
    
    // 牛顿迭代求导，更新下一次迭代的仰角 theta
    theta -= delta_z / (-(v * flyTime) / std::pow(std::cos(theta), 2) + 
             g * flyTime * flyTime / (v * v) * std::sin(theta) / std::pow(std::cos(theta), 3));
  }
  
  // 如果迭代 100 次仍未收敛（可能超出射程），依然返回最后的计算值并返回失败标志
  pitch = theta;
  return false; 
}

double HeroCompensator::getFlyingTime(const Eigen::Vector3d &target_position) const noexcept {
  double distance = std::sqrt(target_position(0) * target_position(0) + 
                              target_position(1) * target_position(1));
  double target_z = target_position(2);
  double theta = std::atan2(target_z, distance); 
  double k1 = 0.47 * 1.169 * (2 * M_PI * 0.02125 * 0.02125) / 2 / 0.041;
  
  return (std::exp(k1 * distance) - 1) / (k1 * velocity * std::cos(theta));
}

std::vector<std::pair<double, double>> TrajectoryCompensator::getTrajectory(
  double distance, double angle) const noexcept {
  std::vector<std::pair<double, double>> trajectory;

  if (distance < 0) {
    return trajectory;
  }

  for (double x = 0; x < distance; x += 0.03) {
    trajectory.emplace_back(x, calculateTrajectory(x, angle));
  }
  return trajectory;
}

double IdealCompensator::calculateTrajectory(const double x, const double angle) const noexcept {
  double t = x / (velocity * cos(angle));
  double y = velocity * sin(angle) * t - 0.5 * gravity * t * t;
  return y;
}

double IdealCompensator::getFlyingTime(const Eigen::Vector3d &target_position) const noexcept {
  double distance =
    sqrt(target_position(0) * target_position(0) + target_position(1) * target_position(1));
  double angle = atan2(target_position(2), distance);
  double t = distance / (velocity * cos(angle));
  return t;
}

double ResistanceCompensator::calculateTrajectory(const double x,
                                                  const double angle) const noexcept {
  double r = resistance < 1e-4 ? 1e-4 : resistance;
  double t = (exp(r * x) - 1) / (r * velocity * cos(angle));
  double y = velocity * sin(angle) * t - 0.5 * gravity * t * t;
  return y;
}

double ResistanceCompensator::getFlyingTime(const Eigen::Vector3d &target_position) const noexcept {
  double r = resistance < 1e-4 ? 1e-4 : resistance;
  double distance =
    sqrt(target_position(0) * target_position(0) + target_position(1) * target_position(1));
  double angle = atan2(target_position(2), distance);
  double t = (exp(r * distance) - 1) / (r * velocity * cos(angle));
  return t;
}
}  // namespace fyt
